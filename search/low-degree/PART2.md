# Low-degree search, part 2: why the square classes are never trivial

Track `search-lowdeg`, follow-up to `REPORT.md` (refereed in `reviews/low-degree/REPORT.md`; the
referee's corrections are applied there). Canonical
configuration names from `surfaces/invariants/NAMES.md` (`7a`..`7h`, `8a`..`8c`; Bremner's square is
on `7b`, the hourglass is `7f`). Status labels as in the repository README.

## Outcome

1. **Why the classes are `-1, 2, 3` and never trivial (task 1).** The constants are values of cell forms
   at special points. *Lemma F*: at a Q-rational place over a point `p`, every relation avoiding the cells
   through `p` has constant `prod l_c(p)`. At the 20 crossing points these values lie in
   `{-2, ..., 4}` (`ARRANGEMENT-CLASSES.md`). *Lemma T*: two cell lines tangent to a conic `M` have
   constant `2 l_c^T adj(M) l_c'`. Together they account for **every** obstruction found:
   - all 65 line records (Lemma F);
   - all 38 rational conic records (Lemma T gives a non-trivial constant on every one, and the full
     constant group on 35 of them, 36 together with Lemma F; on the two circle records `m^2 = S^2 + D^2`
     dropping `{(0,0), (1,0)}` and `{(0,0)}` the missing relation is the product of the four corner
     cells, `(m+S+D)(m-S-D)(m+S-D)(m-S+D) = (-2SD)(2SD)` on the circle, of class `-1`; referee's
     observation);
   - the quartic `Phi`;
   - the quotients track's quartic and quintic (Lemma F at their crossing places).
   *Lemma P* bounds the primes in a constant by the degree. That all constants lie in `<-1, 2, 3>` is now
   a theorem in every degree for negative curves: Theorem F of `exotic/second/REPORT.md`, unrefereed, with
   `<-1, 2>` on `7a` and `<-1, 3>` on `7f`, which the census agrees with. The lemmas here say which value
   occurs on a given curve. **Every non-trivial class of `<-1, 2, 3>` is a 2-adic non-square, so every
   obstruction found by any track is 2-adic**: the raw lift has no 2-adic point over a **smooth** point of
   the plane curve at which all kept entries are non-zero (any valuations), and the normalised lift has no
   2-adic point at all. Over singular plane points the raw lift can have rational points even with a
   non-square constant (referee's example). It is also real for negative classes and 3-adic for all but
   `-2`.
   Status: written proofs, independently refereed (`reviews/low-degree-part2/REPORT.md`); checks are computer algebra.
2. **Theorem P (patterns, no degree bound).** For seven or eight cells, let `C` be a rational curve over
   `Q` with a lift of genus at most one and at most two odd places that are not Q-rational places over
   crossing points. If its forced classes are trivial, then all its crossing odd places lie on one of the
   four lines `S = 0`, `D = 0`, `S = D`, `S = -D`. Every other such pattern is inconsistent or has a
   non-trivial forced class. **Answer to (c): there is no pattern off these four lines with trivial
   classes.** The survivors are listed in `PATTERNS.md`. Status: exhaustive enumeration (`patterns.py`)
   plus written proof, independently refereed (`reviews/low-degree-part2/REPORT.md`), scope as stated in section 3.
3. **Reducible images (task 3).** Every irreducible curve on `X_A` lies over an irreducible plane curve
   or is an exceptional curve over a node. So line pairs, double lines and unions of lines and conics add
   nothing. Lifts of the cell lines of `A` itself have genus at most one in 29 cases, all degenerate.
   Status: written proof, unrefereed.
4. **Families over the fields of definition (task 4).** On 6 plane curves (16 records) there are
   infinitely many **rational** boards with nine distinct entries whose kept entries are squares in a
   biquadratic field:
   - `Q(i, sqrt 3)` on the line `2m = S`, for `7b` (Bremner's), `7d`, `7e`, `7h`, and for `8b` with
     **eight** kept entries (`36 1 -1 / -25 12 49 / 25 23 -12`);
   - `Q(sqrt 2, sqrt 3)` on two lines and a five-tangent conic, for `7e`, `7g`, `7h` (the Lo Shu square
     lies on one of them);
   - `Q(i, sqrt 2)` on two conics, for `7a`.

   Every family found needs a biquadratic field: no curve with a quadratic field of definition gave a
   rational point. The two quadratic-field conics whose components are defined over their own field
   (`7e` over `Q(sqrt 2)`, `7b` over `Q(i)`) have rank bounds `[0, 2]` and no point found, so they are
   open. Status: computer algebra (exact arithmetic; the `ellrank` bounds agree).
5. **Genus-one sextics with `B = 0` (task 2).**
   - Lemma S (written proof, unrefereed): at most three even lines per class. If three are in one class,
     the sextic is the image of a plane cubic under the squaring map relative to those three cells, and
     the other four cells must be totally tangent conics (case S3).
   - Case S3 was scanned over `F_7` for all 256 bases. Apart from cubics invariant under a sign change
     (whose image is a cubic, not a sextic), there is one mod-7 solution, on `7d`. It does not lift to
     `Z_7`, and the same basis has no solution mod 11 or 13. This is evidence, not proof.
   - Case S2 (`2+2+2+1`) is open.
6. **Corrections after review of part 1**, applied to `REPORT.md` and `SQUARE-CLASSES.md`, and confirmed by
   the referee of this part (`reviews/low-degree-part2/REPORT.md`). That referee also checked the stronger
   summary of Theorem K by the conjugate-intersection test: a quadratic-field conic meets its conjugate in
   at most four rational points, and none of the nine non-degenerate such points gives the required
   squares over `Q`.
   - C2(b) is now stated on the smooth locus where all kept entries are non-zero;
   - the quadratic-conic field caveat is stated (32 raw pairs, 2 joint orbits, with trivial relative
     classes);
   - the fourth relation of `Phi` is added, so its field is exactly `Q(sqrt 2, sqrt 3)`;
   - joint orbit keys are used.

   `census.json` was regenerated.

No new magic square with seven rational square entries was found.

Reproduce (all exact unless stated; `sage-python` is Sage 10's Python; times on a loaded machine):

| script | what | time |
|---|---|---|
| `.venv/bin/python -I search/low-degree/square_class_arrangement.py` | `ARRANGEMENT-CLASSES.md` | seconds |
| `.venv/bin/python -I search/low-degree/check_lemma_t.py` | Lemma T on 1,593 tangent pairs; which lemma explains each conic | seconds |
| `.venv/bin/python -I search/low-degree/patterns.py` (`--validate`: Lemma F on the line census) | `PATTERNS.md`, `patterns.json` | 10 min |
| `.venv/bin/python -I search/low-degree/cell_line_lifts.py` | lifts over the cell lines of `A` | seconds |
| `sage-python search/low-degree/quadratic_conics_relative.py` | relative classes of the quadratic-field conics | 2 min |
| `.venv/bin/python -I search/low-degree/quadratic_families.py` | Jacobians, twist ranks, rational points | 5 min |
| `sage-python search/low-degree/quadratic_conic_ranks.py` | ranks over `Q(sqrt 2)`, `Q(i)` | 2 min |
| `.venv/bin/python -I search/low-degree/families_table.py` | `FAMILIES-OVER-K.md`, exact re-check of examples | seconds |
| `.venv/bin/python -I search/low-degree/sextic_s3_scan.py 7` | case S3 over `F_7` (numpy) | 7 min |
| `.venv/bin/python -I search/low-degree/sextic_s3_scan.py --one 7d '[[0,1],[1,0],[1,1]]' 11 13` | follow-up | 5 min |
| `.venv/bin/python -I search/low-degree/sextic_lift.py 7 0 1 1 0 2 3 6 4 1 4` | Hensel lift of the 7d candidate | 5 min |

## 1. The square-class arrangement

`square_class_arrangement.py` writes `ARRANGEMENT-CLASSES.md` (and `arrangement_classes.json`). It
lists the classes in `Q^*/Q^*2` of the nine cell values at every multiple point of the 17 degenerate
lines (the 9 cell lines and the 8 coincidence lines `S = 0`, `D = 0`, `S = +-D`, `S = +-2D`, `2S = +-D`),
and the proportional groups of cells along each degenerate line.

Facts read off the table (computer algebra, exact; elementary):
- The 17 lines have 45 multiple points: the 20 crossing points of the cell lines, the point
  `O = (1:0:0)` where all 8 coincidence lines meet, and 24 points where a cell line meets coincidence
  lines only.
- **Each crossing point lies on exactly one coincidence line.** The line through `O` and the crossing
  point of `c, c'` is `l_c = l_c'`. `S = 0`, `D = 0`, `S = D`, `S = -D` carry three crossing points each,
  the other four coincidence lines two each.
- At the 20 crossing points, with primitive integer coordinates, every cell value lies in
  `{-2, -1, 0, 1, 2, 3, 4}`. Their classes are in `{1, -1, 2, -2, 3}`, so every product of cell values
  there lies in the group `<-1, 2, 3>`. At the 24 other points the class `5` also occurs (e.g. `(-2:2:1)` on
  `m + S = 0` and `S = 2D`).

## 2. Forced square classes

Notation as in `REPORT.md` section 2. `C` is a geometrically integral plane curve over `Q`, `A` a
cell set with `|A| >= 4`, `N` the group of relations (even subsets `n` of `A` such that `prod_{c in n} l_c`
is a constant times a square on `C`), and `kappa_n` the constant, a class in `Q^*/Q^*2` (Proposition C2).

**Lemma F (evaluation).** Let `P` be a place of `C~` defined over a field `F` of characteristic zero,
lying over the point `p` of `P^2(F)`. Let `n` be a relation such that `l_c(p) != 0` for every `c` in
`n`. Then `kappa_n = prod_{c in n} l_c(p)` in `F^*/F^*2`, for any representative of `p`.

*Proof.* `prod_{c in n} l_c = kappa_n h^2` as forms on `C~`, with `h` a form over `Q`. Evaluate at `P`.
The left side is the product of the `l_c(p)` times `mu^{|n|}` (`mu` the scaling of the
representative), which is non-zero, and `|n|` is even. So `h(P) != 0`, and the classes agree. QED.
*Status: written proof, unrefereed (elementary).*

So **every Q-rational place over a crossing point forces the classes of all relations that avoid the
cells through that point**, with values in `<-1, 2, 3>` read off `ARRANGEMENT-CLASSES.md`. Forced
values at different places must agree; otherwise no curve over `Q` has that place data.

**Lemma T (two tangent cells on a conic).** Let `C` be a smooth conic with symmetric matrix `M`,
`N = adj(M)`, and let the cell lines `c != c'` be tangent to `C`. Then `{c, c'}` is a relation and
`kappa_{c,c'} = 2 * (1, i, j)_c N (1, i, j)_c'^T` in `Q^*/Q^*2`.

*Proof.* In coordinates with `l_c = x`, `l_c' = y`, every conic tangent to both lines is
`xy = mu (px + qy + rz)^2`, with `mu r != 0` for a smooth conic. On it `xy = mu * square`, so
`kappa = mu`. Directly, `adj(M)_12 = mu r^2 / 2` for this equation. Both sides scale by squares under
`M -> sM` (`adj(sM) = s^2 adj(M)`), and the bilinear expression is covariant under the coordinate
change. QED. *Status: written proof, unrefereed.* Checked (`check_lemma_t.py`) on all 1,593 tangent
pairs of the conic census (six to nine cells), with no mismatch. For Carlson's conic and the cells
`(1,0)`, `(0,1)`, it gives `kappa = 3`.

**Lemma P (primes in kappa).** Let `C` be rational of degree `d`, with a proper parametrisation by
primitive integral binary forms, and let `n` be a relation of size `s`. If `p` is a prime with
`p + 1 > (s + 1) d`, and no `l_c` (`c` in `n`) vanishes identically on the reduction of the
parametrisation mod `p`, then `v_p(kappa_n)` is even. For odd such `p`, `kappa_n` is a square in `Q_p`
iff `prod l_c` is a square in `F_p` at one (equivalently every) point of `P^1(F_p)` where the reduced
parametrisation is defined and no `l_c` vanishes.

*Proof.* At most `d` points of `P^1(F_p)` are base points of the reduced parametrisation, and each
`l_c` has at most `d` zeros on the others. So some `tau` in `P^1(F_p)` avoids all of them. Lift `tau` to
`Z_p`. The image is a `p`-primitive point at which every `l_c`, `c` in `n`, is a `p`-adic unit. Apply
Lemma F over `Q_p`; the second claim is Hensel's lemma. QED. *Status: written proof, unrefereed.*

For lines (`d = 1`, `s = 2`) only `p = 2` can divide `kappa`, apart from primes at which the line
reduces into a cell line. For conics (`d = 2`, `s = 2`) only `p <= 5` can, again apart from degenerate
reduction. This explains part of the observation that all constants found lie in `<-1, 2, 3>`.

**Proposition L (all obstructions found are local, at 2).** Every non-trivial class of `<-1, 2, 3>` is a
non-square in `Q_2`. (The odd ones `-1, 3, -3` are `7, 3, 5 mod 8`; the even ones have odd 2-adic
valuation.) Hence, whenever a relation constant `kappa_n` is a non-trivial element of `<-1, 2, 3>`,
the lift of `C` to `X_A` has no `Q_2`-point with non-zero `A`-entries over the smooth locus of `C`
(Proposition C2(c) over `Q_2`). The obstruction is also real when `kappa_n < 0`: no real board on `C`
has its `A`-entries of one sign. It is also 3-adic when `kappa_n` is `-1, 2, +-3, +-6` (not when it is
`-2`).

| class | non-square in `R` | in `Q_2` | in `Q_3` |
|---|---|---|---|
| -1 | yes | yes | yes |
| 2 | no | yes | yes |
| -2 | yes | yes | no |
| 3 | no | yes | yes |
| -3 | yes | yes | yes |
| 6 | no | yes | yes |
| -6 | yes | yes | yes |

Every relation constant in the census (lines, conics, the quartic `Phi`; `REPORT.md` section 6), and the
constants `-1, 2, -2` of the quotients track's quartic and quintic, lie in `<-1, 2, 3>`. **So every
obstruction found so far by any track is 2-adic:** the lifted curve has no 2-adic point off the
degenerate locus. *Status: computer algebra (exact) on top of the lemmas; written proof, unrefereed.*

How the census obstructions arise (checked, `patterns.py --validate`, `check_lemma_t.py`):
- **Lines:** all 65 line records with seven to nine cells: every non-trivial constant is a product of
  cell values at a crossing point on the line (Lemma F). There are no exceptions.
- **Conics:** all 38 rational records: every one has a pair of tangent cells with non-trivial constant
  (Lemma T). For 19 of them Lemma F also applies.
- **The quotients track's curves on `7d`** (`surfaces/quotients/REPORT.md` section 4). The quartic
  `Gamma_A2` has its three odd places over the single crossing point `(0:1:0)`, and the quintic its four
  odd places over the four crossing points of the centre line `m = 0`. In both, Lemma F forces the class
  `-1`, which is exactly their recorded obstruction (checked with `patterns.analyse`).
- **The quartic `Phi`:** its cusps `(+-1:0:1)` are Q-rational places over crossing points. Lemma F
  there forces the class `2` on the relation formed by one cell from each of the four classes. The
  pair constants `2, 3, 6` come from the three representations of `Phi`
  (`(G_k)^2 = kappa_k S^2 * (pair product)` on `Phi`).

## 3. Patterns of odd places (task 1(c))

Let `C` be rational with a lift of genus at most one for a seven- or eight-cell set `A`, so `B <= 4`.
Its **pattern** records, for each odd place (counted geometrically), the set `O` of cells of `A` with
odd order there, and whether the place is a **crossing place** (Q-rational, over one of the 20 crossing
points) or a **free place** (all others). The pattern determines `N`: `n` is in `N` iff `|n|` and every
`|n & O|` are even. By Lemma F each crossing place forces the classes of the relations avoiding the cells
through it. A free place is odd for exactly one cell if it lies over a point of a single cell line.
Otherwise it is an irrational place over a crossing point and comes with its Galois conjugates, which
have the same `O`.

`patterns.py` enumerates every pattern with `B <= 4` for each of the eleven configurations. For each it
decides whether the forced classes are consistent (they extend to a homomorphism on `N`) and whether
they are all trivial. Results (`PATTERNS.md`). The table counts **raw patterns**. "Survive" includes the
patterns with no forced class at all (zero forced rank: those without a rational crossing odd place; for
`7b`, 32 of the 181). `PATTERNS.md` lists the survivors of positive forced rank up to the stabiliser.

| configuration | crossing places only: patterns / inconsistent / forced non-trivial / survive | at most two free places: patterns / survive |
|---|---|---|
| 7a | 15857 / 14935 / 903 / 19 | 28195 / 180 |
| 7b | 16259 / 15721 / 519 / 19 | 28798 / 181 |
| 7c | 15149 / 14275 / 856 / 18 | 27068 / 121 |
| 7d | 16664 / 16169 / 476 / 19 | 29401 / 180 |
| 7e | 15540 / 15106 / 416 / 18 | 27654 / 121 |
| 7f | 16623 / 15864 / 732 / 27 | 29340 / 163 |
| 7g | 16559 / 16129 / 411 / 19 | 29240 / 178 |
| 7h | 16937 / 16367 / 552 / 18 | 29795 / 119 |
| 8a | 21978 / 21354 / 602 / 22 | 39616 / 150 |
| 8b | 22663 / 22057 / 584 / 22 | 40646 / 150 |
| 8c | 23255 / 22699 / 534 / 22 | 41515 / 148 |

**Theorem P.** Let `A` be a seven- or eight-cell configuration and `C` a geometrically integral rational
curve over `Q` whose lift to `X_A` has genus at most one. Suppose that at most two of its odd places are
free, i.e. all the others are Q-rational places over crossing points. If the forced classes of Lemma F
are trivial, which is necessary for the lift to have components over `Q`, then **all crossing odd places
of `C` lie on one of the four coincidence lines** `S = 0`, `D = 0`, `S = D`, `S = -D` (the ones through
three crossing points; no survivor uses `S = +-2D` or `2S = +-D`).
In every other case either some relation constant is a non-trivial element of `<-1, 2, 3>`, so the
obstruction is 2-adic (Proposition L), or the pattern is inconsistent and no curve over `Q` has it.

*Proof.* Lemma F and Proposition C2 reduce the statement to the pattern, and the patterns are finite in
number: at most four places, each with a crossing point (20) and an odd set, or free. `patterns.py`
enumerates them exhaustively, with the parity condition that every cell is odd at a number of places of
the same parity as `deg C`. For each it solves the forced-class system over `F_2`. Every survivor has its
crossing places on one coincidence line. *Status: written proof, independently refereed
(`reviews/low-degree-part2/REPORT.md`), with an exact enumeration reproduced by the referee.* The scope
is exactly as stated: Q-rational odd places of the normalisation over crossing points. Even contacts at
other crossing points, and irrational places over rational crossings (which count as free), are not
restricted. `B = 0` satisfies the theorem vacuously. Patterns with three or four free places are not
covered, although one crossing place can still force a class there (referee's example on `7a`: one
centre-odd place over `(0:0:1)`, one free centre-odd place and two free places odd only for `(-1,1)`;
the relation `{(0,-1), (0,1)}` avoids the crossing and is forced to `-1`).

Remarks.
1. The survivors are necessary conditions, not realised patterns. Most are patterns of the degenerate
   lines `S = 0`, `D = 0`, `S = +-D` or sub-patterns of them; some repeat a crossing over different places
   and cannot be patterns of the lines themselves. On a coincidence line `l_c = l_c'`, the cells pair off
   as equal, and the values at its crossing points make every relation avoiding a point trivial. **The
   guidance for the searches is therefore:** in a rational curve with trivial square classes and at most
   two free odd places, the Q-rational odd places of the normalisation that lie over crossing points all lie
   over crossing points of one of `S = 0`, `D = 0`, `S = D`, `S = -D`. Even contacts at other crossings,
   irrational odd places, and curves with `B = 0` are not restricted by this. Of the surviving orbits with at least two crossing points, 270 use `D = 0`, 144 use `S = 0`,
   17 `S = D` and 1 `S = -D` (counts summed over the three enumeration modes, which overlap;
   `PATTERNS.md`).
2. Test cases. Every non-degenerate line of Theorem L has at least two crossing places off a coincidence
   line, and Lemma F predicts its constants (65 of 65). The quotients track's quartic `Gamma_A2` (`7d`) has
   all three odd places over the single crossing point `(0:1:0)`. Lemma F there forces `-1`, exactly its
   obstruction. Carlson's conics have two free places (the centre line meets them at irrational points),
   so Theorem P says nothing about them; their constant `3` comes from Lemma T.
3. Genus-one curves with `B = 0` have no odd places. Lemma F still applies at their rational places over
   crossing points, for example the cusps of `Phi`.
4. **The answer to question (c) is: no.** There is no pattern with at least two crossing places not
   on one of the four lines `S = 0`, `D = 0`, `S = +-D` whose forced classes are trivial (within the scope
   above). Free places carry no forced class. Curves whose odd places are mostly free (such as tangent
   conics) are therefore governed by constants at their even places: Lemma T for conics, and Lemma T' of
   `PART3.md` in general. For them no purely combinatorial statement can exist: on six-cell surfaces the
   same shapes come in families with varying constants.

## 4. Reducible plane images, singular conics and curves in the branch locus (task 3)

**Proposition R.** Let `Y` be an irreducible curve on `X_A` or on its minimal resolution `X~_A`
(`|A| = 7, 8, 9`). Then exactly one of the following holds.
(a) `Y` is contracted by `pi`. Then it is the exceptional curve over a node of `X_A`, a smooth rational
curve. The nodes lie over the triple points of `A` (2^(k-4) over each grid line contained in `A`;
`surfaces/invariants/REPORT.md`), and every point of `Y` is a board with three zero entries.
(b) `pi(Y)` is an irreducible plane curve `C`, and `Y` is (the strict transform of) an irreducible
component of `pi^{-1}(C)`.
Consequently an irreducible curve of genus at most one never lies over a reducible plane curve: a
"line pair" or a curve whose components are lines and conics contributes exactly the lifts of its
components. A singular conic is a line pair or a double line, so its contribution is that of lines.
The complete list of irreducible curves of genus at most one on `X_A` (`k = 7, 8`) with plane image of
degree at most two is therefore:
1. the exceptional curves over the nodes (degenerate);
2. the lifts of the cell lines of `A`, which lie in the branch locus (degenerate; listed below);
3. the lifts of the lines of Theorem L;
4. the lifts of the smooth conics of Theorem K (rational and over quadratic fields).

*Proof.* `pi` is finite on `X_A`, so a curve contracted by the composite `X~_A -> P^2` is exceptional
for the resolution. The singularities of `X_A` are the nodes, whose exceptional curves are smooth
rational curves over the corresponding triple point. Otherwise `pi(Y)` is an irreducible curve `C` (the
image of an irreducible curve), and `Y` lies in `pi^{-1}(C)`, a curve with finitely many components.
Being irreducible of dimension one, it is one of them. QED. *Status: written proof, unrefereed.*

*Lifts of the cell lines of `A`* (`cell_line_lifts.py`). For `c` in `A`, the preimage of `l_c = 0`
lies in `{x_c = 0}`. Over it, the reduced generic preimage has total degree `2^(k-2)` over the line,
with the sign group acting. It is branched at the `B'` distinct points where the other cell lines of `A`
meet `l_c`, and each geometric component has degree `2^(B'-1)` over the line (geometric rank `B' - 1`).
By Lemma L1 every component has genus `1 + 2^(B'-3)(B'-4)`. Genus at most one occurs for 29 of the 80 pairs (configuration, cell of `A`) with
seven or eight cells. Genus 0 occurs on `7a` and `7f` (the centre line, `B' = 3`) and `7c` (cell
`(1,1)`). The relation constants are `-1` or `2` throughout. All these curves are degenerate (a zero
entry). The genus-one curves over the centre line `m = 0` of `9a` (Auel-Singer's sixteen) are the
nine-cell case of this list.


## 5. Families over the fields of definition (task 4)

Every lift of genus at most one found so far is defined over a small multiquadratic field `K`. Lines
and rational conics give `K = Q(sqrt G)` for the group `G` of relation constants. The two
quadratic-field conics of `REPORT.md` 4.2 with trivial relative classes give `K` = the conic's field. For
genus one, the components are unramified covers of the quotient `Y' : z^2 = prod_{c in n} l_c` (`n` a
product of cells whose odd support is all four branch places). So their Jacobian is isogenous over `K` to
`E = Jac(Y')`, which is defined over `Q`, and `rank E(K) = sum_{delta in G} rank E^(delta)(Q)`. This
applies to the rationally parametrised lines and conics over `Q`. It does not apply to the quadratic-field
conics: the `7b` one has a non-rational `j`.

Two kinds of family are distinguished.
- **Rational boards with entries square in `K`.** These are boards with rational entries, nine distinct
  and non-zero, whose seven (or eight) kept entries are squares in `K`; equivalently, the kept entries lie
  in one coset of `G` in `Q^*/Q^*2`. Such a board is a `Q`-point of the twist of `Y'` by
  `delta = class of prod_{c in n} l_c(t)`. There are infinitely many as soon as one non-degenerate point
  lies on a twist with `rank E^(delta)(Q) >= 1` (genus 1), or on the curve itself (genus 0).
- **Boards over `K`.** These have entries in `K` and kept entries squares in `K`. There are infinitely
  many when `rank E(K) >= 1` and the component has a `K`-point.

`quadratic_families.py` computes `E`, the ranks of all its twists (`ellrank`; lower bound equals upper
bound in every case below), and searches `t = a/b` with `|a|, b <= 12`. `families_table.py` re-checks every
example board with integer arithmetic and writes `FAMILIES-OVER-K.md` (74 rows). **There are infinitely
many rational boards with seven kept entries square in `K` on 16 of these (curve, cell set) records,
which involve 6 distinct plane curves up to symmetry.** One of them carries eight kept entries:

| configuration | curve | genus | `K` | rank of `E` over `K` | example board |
|---|---|---|---|---|---|
| `7a` | conic `2m^2 - 2mS + S^2 - D^2 = 0` | 1 | `Q(i, sqrt 2)` | 1 | `-1 -32 9 / 2 -8 -18 / -25 16 -15` |
| `7a` | conic `9m^2 - 8S^2 - 8SD + 16D^2 = 0` | 1 | `Q(i, sqrt 2)` | 2 | `9 -18 -15 / -32 -8 16 / -1 2 -25` |
| `7b` (Bremner's) | line `2m = S` | 1 | `Q(i, sqrt 3)` | 2 | `36 1 -1 / -25 12 49 / 25 23 -12` |
| `7d` | line `2m = S` | 0 | `Q(i, sqrt 3)` | (genus 0) | `12 1 -1 / -9 4 17 / 9 7 -4` |
| `7e` | line `2m = S` | 1 | `Q(i, sqrt 3)` | 1 | `12 9 -9 / -17 4 25 / 17 -1 -4` |
| `7e` | conic `8m^2 - 8mS - 16S^2 = 9D^2` | 1 | `Q(sqrt 2, sqrt 3)` | 2 | `216 2 289 / 242 169 96 / 49 336 122` |
| `7g` | conic `8m^2 - 8mS - 16S^2 = 9D^2` | 0 | `Q(sqrt 2, sqrt 3)` | (genus 0) | `216 338 25 / 2 193 384 / 361 48 170` |
| `7g` | line `m - 3S - D = 0` | 1 | `Q(sqrt 2, sqrt 3)` | 1 | `25 16 10 / 2 17 32 / 24 18 9` |
| `7h` | line `m - 2S - D = 0` | 1 | `Q(sqrt 2, sqrt 3)` | 2 | `8 3 4 / 1 5 9 / 6 7 2` |
| `7h` | conic `8m^2 - 8mS - 16S^2 = 9D^2` | 1 | `Q(sqrt 2, sqrt 3)` | 3 | `384 1058 1 / 98 481 864 / 961 -96 578` |
| **`8b`** | line `2m = S` | 1 | `Q(i, sqrt 3)` | 2 | `36 1 -1 / -25 12 49 / 25 23 -12` |

(Rows list one cell-set orientation per curve. The same lines and conics recur on other configurations in
`FAMILIES-OVER-K.md`.) Reading the examples: on `8b`, the board `36 1 -1 / -25 12 49 / 25 23 -12` has all
eight lines summing to 36, and every entry except the released `23` is `+-` a square or `+-3` times a
square. The line `2m = S` carries infinitely many such boards: the points lie on the twists by `3` and
`-3`, each of rank one. On `7h`, the Lo Shu square `8 3 4 / 1 5 9 / 6 7 2` lies on `m - 2S - D = 0`; its
seven entries other than 5 and 7 are squares in `Q(sqrt 2, sqrt 3)`, and the twist through it has rank
one.

None of these is a solution of the prize problem: over `Q` every one of these curves is blocked by its
relation constants (Proposition L). They are families "up to the obstruction", with the classes
`{1, 2, 3, 6}`, `{+-1, +-3}` or `{+-1, +-2}` in place of squares. For the field `K` alone (the
orchestrator's question): every family found needs a **biquadratic** `K`. None of the lines or rational
conics with a quadratic field (`G = {1, d}`: Carlson's conic with `Q(sqrt 3)`, the conics with
`Q(sqrt 2)`, `Q(sqrt 6)`, `Q(i)`) gave a point with rational entries up to height 12. Michaud-Rodgers'
hourglass family over `Q(sqrt 3)` has entries in `Q(sqrt 3)`, not in `Q`. Status: computer algebra
(exact arithmetic, `ellrank` bounds that coincide).

Quadratic-field conics with trivial relative classes (`quadratic_conic_ranks.py`). On `7e` over
`Q(sqrt 2)` the Jacobian of the genus-one quotient has rational `j = 10976`. On `7b` over `Q(i)` it has
`j = -(11136 i + 10048)/25`. Simon's 2-descent over `K` gives rank bounds `[0, 2]` for both, and a search
of `s = (a + b sqrt d)/c` (`|a|, |b| <= 6`, `c <= 3`) found no `K`-point of the lift with all kept
entries non-zero. Whether these give families of boards over `Q(sqrt 2)` and `Q(i)` is **open** (rank and
existence of a point both undecided).

## 6. Genus-one sextics with `B = 0` (task 2)

Let `C` be a plane sextic of geometric genus one, `E` its normalisation, `H = nu^* O(1)` (degree 6),
and `U` the 3-dimensional space of plane linear forms in `H^0(E, H)` (6-dimensional). `B = 0` for seven
cells means that seven cell lines are **even**: `nu^* l_c = 2 D_c` (Lemma C0).

**Lemma S.** (a) A line is even iff `l|_E = s^2` with `s` in `H^0(D)` for one of the four classes `D`
with `2D ~ H`; `deg D = 3`. In `P(H^0(H)) = P^5` the squares of class `D` form a Veronese surface
`V_D`, and the even lines of class `D` are the points of the plane `P(U)` on `V_D`.
(b) A plane meets a Veronese surface in at most three points unless it contains one of its conics. In the
latter case `U = Sym^2 W` for a pencil `W` in `H^0(D)`, and the plane map factors through a conic, which
is impossible for a birational image of degree six. So there are at most three even lines per class and
at most twelve in all.
(c) Three even lines `c1, c2, c3` of one class are never concurrent. If `l_ci = s_i^2`, then
`s1, s2, s3` is a basis of `H^0(D)`, `|D|` maps `E` to a plane cubic `E'`, and `C` is the image of `E'`
under `(x:y:z) -> (x^2 : y^2 : z^2)` in the coordinates `(l_c1 : l_c2 : l_c3)`. Every other cell form
becomes a diagonal conic `Q_c = a x^2 + b y^2 + c z^2`, with `(a, b, c)` fixed by the grid once the
scalars are absorbed into `x, y, z`. `B = 0` for `A` means exactly that the four conics `Q_c`,
`c in A - {c1, c2, c3}`, are **totally tangent** to `E'` (their contact divisor is even).
(d) Seven even lines in four classes of at most three split as `3+3+1`, `3+2+2`, `3+2+1+1` (case S3:
some class has three lines, so (c) applies) or `2+2+2+1` (case S2).

*Proof.* (a) As for Lemma Q1(b): `nu^* l = 2D` gives `2D ~ H`, and the line corresponds to `s^2`, `s` in
`H^0(D)`. (b) If four points `v(p_i)` of the Veronese image lie in a plane, the `p_i` impose at most three
conditions on conics, so they are collinear on a line `lambda`. The plane then contains the conic
`v(lambda)`, which three of its points already span. Then `U` is spanned by squares of a pencil `W`, so
`U = Sym^2 W`, and the plane map is `E -> P(W^*) -> conic`, which is not birational onto a sextic.
(c) Three collinear points of `P(U)` on `V_D` would put three points of a Veronese surface on a line;
the surface contains no line, and a line meets it in at most two points. So the forms are independent
and the cells are not concurrent. If the `s_i` were dependent, the three squares would lie in
`Sym^2 W`, which (b) excludes. So they form a basis, and `E'` is the cubic model of `E` by `|D|`.
`l_c1, l_c2, l_c3` are a basis of the plane linear forms, so every cell form is a fixed combination of
them. (d) is counting. QED. *Status: written proof, unrefereed.*

So case S3 is a finite, explicit problem: for each configuration `A` and each non-concurrent triple
`c1, c2, c3` in `A` (253 in all: 30, 31, 31, 32, 32, 32, 32, 33 for `7a`..`7h`, per the referee), find the
smooth plane cubics totally tangent to
four given diagonal conics. The problem is overdetermined by three (nine parameters against twelve
conditions), so solutions are rigid and should be rare.

**Finite-field scan of case S3** (`sextic_s3_scan.py`). Every cubic `F` with `F|_Q1` a square is
`R(G^2) + Q1 L`, where `G` is a binary cubic on the parametrised conic `Q1`, `L` a linear form and `R`
a fixed lift. The scan runs through all `(G, L)` over `F_p` and tests the other three conics
exactly (square test of binary sextics). It keeps the smooth cubics: those with no rational singular
point and a point count in the Hasse interval, which excludes the reducible ones. A positive control
(a random smooth cubic with two totally tangent diagonal conics, rediscovered by the scan) passes.
Results at `p = 7` (`sextic_s3_scan_p7.json`): all 253 (configuration, basis) pairs were scanned
completely. A characteristic-zero S3 solution is caught by this sieve at a degree-one prime only when the
split cubic model has good reduction there and the squaring map stays birational onto a sextic. A
non-invariant cubic can specialise to a sign-invariant one, and the diagonal rescaling to split
coordinates can need an extension of the residue field. The same qualifications apply to the negative
scans at 11 and 13. Smooth solutions occur for 10 bases. In all but one case
every solution cubic is invariant under a sign change `x -> -x`, `y -> -y` or `z -> -z`. Then
`(x:y:z) -> (x^2:y^2:z^2)` is 2:1 on it and the image is a cubic, not a sextic, so these are not genus-one
sextics. **The one exception is on `7d`** (basis `(0,1), (1,0), (1,1)` and its mirror image under the
stabiliser `j -> -j`). There four smooth cubics form one orbit under the sign changes, hence one
candidate sextic mod 7. In these coordinates `x^2 = m + D`, `y^2 = m + S`, `z^2 = m + S + D`. The other
four cells become `x^2 + y^2 - z^2`, `2x^2 + y^2 - 2z^2`, `x^2 + 2y^2 - 2z^2` and the line pair
`2y^2 = z^2`. The mod-7 cubic is
`x^2 y + x^2 z + 3 x y^2 + 2 x y z + 4 y^3 + y^2 z + 4 y z^2 + 6 z^3`.
Follow-up. The same basis at `p = 11` and `p = 13` has no solution at all. `sextic_lift.py` sets up the
full system for this basis over `Z`: 24 equations in the cubic and the three binary cubics. Its Jacobian
at the mod-7 point has full column rank 21, but the first Hensel step is inconsistent. So **the mod-7
point is not the reduction of a 7-adic solution**: there is no genus-one sextic of type S3 over any
number field whose reduction at a degree-one prime above 7 is this cubic. Up to the sign changes and the
mirror basis, this was the only non-degenerate mod-7 solution.

*Status of case S3:* computer algebra, finite-field evidence, **not a proof**. Every S3 solution over a
number field with a degree-one prime above 7 and good reduction there would have been seen; none was.
A complete exact treatment (one Groebner system per basis, 256 systems) is proposed under "Next".

*Lemma Theta check* (`exotic/second/REPORT.md`, unrefereed). Suppose a genus-one curve with `B = 0`
misses the triple point of a complete grid line of `A`, and two of that line's cells are in one class.
Then its degree is divisible by 4. `Phi` satisfies this: it misses the triple point `(1:1:0)` of the
complete line `i = -1` of `7g`, whose cells `(-1,-1), (-1,1)` share a class, and `deg Phi = 4`. For a
sextic, the lemma forces it through the triple point of every complete grid line of `A` that has two
cells of one class. In the coordinates of case S3 the `7d` candidate passes through `(x:y:z) = (1:0:0)`, which lies over the triple point `(-1:1:0)` of `i = 1`. It misses
those of `i = 0` and `j = 0`. So if it lifts, the cells of each of those two lines lie in three
different classes.

*Case S2 (`2+2+2+1`): open.* Each class contributes two points of `P(U)` on its Veronese surface. A
normal form analogous to Lemma Q1(c) would need the geometry of normal elliptic sextics projected from a
plane, and is not done here.

## Statements for Lean

1. **The square-class arrangement (finite).** For the 20 crossing points (primitive integer coordinates),
   every cell value lies in `{-2, ..., 4}`. Each crossing point lies on exactly one coincidence line, and
   `S = 0`, `D = 0`, `S = +-D` carry three each. Decidable by computation.
2. **Lemma F, Lemma T, Lemma P.** Elementary: evaluation of a polynomial identity, an explicit
   `adj`-computation, and a counting argument on `P^1(F_p)`. Lemma T reduces to the identity
   `adj(M)_12 = mu r^2 / 2` for `M` the matrix of `xy - mu (px + qy + rz)^2` (`ring`).
3. **Proposition L (2-adic part).** "Every non-trivial element of `<-1, 2, 3>` is not a square in `Q_2`"
   reduces to: odd squares are `1 mod 8`, and `-1, 3, -3` are `7, 3, 5 mod 8`. `decide` on residues.
4. **Theorem P, finite core.** The enumeration of `patterns.py`: patterns, parity condition, `F_2`
   consistency. About 30,000 patterns per configuration and a 3-bit class vector per point. It is feasible
   as a `decide`-style certificate only with a compact encoding. Proposed as a later target.

## Next

Ordered by expected value.

1. **Search where Theorem P points.** In a rational curve with trivial classes and at most two free odd
   places, the Q-rational odd places of the normalisation over crossing points lie over crossing points of
   one of `S = 0`, `D = 0`, `S = +-D`. Even contacts elsewhere, irrational odd places and `B = 0` are not
   restricted. The branch-census and ff-census tracks can restrict their rational-curve patterns
   accordingly (a necessary condition). This is done in `PART3.md`.
2. **Patterns with three or four free places.** Lemma F can still force a class through a single
   crossing place, but most constants are not combinatorial. The analogue of Lemma T at tangency places
   is Lemma T' of `PART3.md`.
3. **Case S2 of the sextics** (`2+2+2+1`), and an exact (Groebner) confirmation of the S3 scan.
4. **Curves outside Theorem F.** Lifts of genus at most one with `Y^2 >= 0` are singular, and
   Lemmas F and T still apply to them. The one census example is a genus-one conic lift on `7h`. The next
   step is to list such lifts in the census (via `Y^2 = 2g - 2 + 2 delta - 2^(r-1) d`) and test them
   against Theorem P.
5. **2-adic analysis.** Theorem F (`exotic/second`) puts every constant of a negative curve in
   `<-1, 2, 3>`, so every obstruction of a negative curve over `Q` is 2-adic (Proposition L). A curve with
   trivial classes therefore needs 2-adic points on its lift. A 2-adic analysis of the seven-square
   surfaces (which have `Q_2`-points, for instance Bremner's square) near the four coincidence lines of
   Theorem P is the natural next question.
