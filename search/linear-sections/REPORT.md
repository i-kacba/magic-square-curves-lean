# Linear sections: curves on the seven-, eight- and nine-square surfaces classified by their span

Track `linear-sections` (Stage III). Status labels as in the repository README. Configuration names
(`7a`..`7h`, `8a`..`8c`, `9a`) are those of `surfaces/invariants/configurations.json`; records are keyed by the
explicit cell list of the representative.

## Outcome

1. **Michaud-Rodgers' curves reproduced exactly (task 1).** On the hourglass surface (his orientation releases the
   cells `(-1,1), (1,-1)`; the canonical representative `7f` releases `(-1,-1), (1,1)` and is its image under the
   sign change `D -> -D`, i.e. `(i, j) -> (i, -j)`) his conic
   lies in the plane `x_c = x_a + x_b, x_e = (x_a - x_b)/sqrt3, x_f = (2x_a + x_b)/sqrt3, x_g = (x_a + 2x_b)/sqrt3`
   with `(2/3)(x_a^2 + x_a x_b + x_b^2) = x_d^2`; its plane image is Carlson's conic `4(S^2 + SD + D^2) = 3m^2`
   (mapped 2:1). The 32 conics are one orbit of the covering group, all defined over `Q(sqrt 3)` and not
   over `Q`; they are exactly the preimages of the 32 lines of the six-cell K3 surface obtained by
   dropping the centre. His degree-4 curves are the 8 components of the lift of the line `2m + S = 0`
   (`N = 4` branch points, `r = 3`; `D -> -D` fixes this line, and in `pencils.json` its orbit under the stabiliser
   of `7f` is represented by `2m - S = 0`): genus one, defined over `Q(i, sqrt 3)`,
   each isomorphic over that field to
   `E0 : x_b^2 - x_e^2 = 2x_d^2, x_c^2 + x_e^2 = 2x_d^2`, whose Jacobian is `y^2 = x^3 - 4x` (conductor 64);
   the quadratic twists by `1, -1, 3, -3` have ranks `0, 0, 1, 1`, so **rank 2 over `Q(i, sqrt 3)`**.
   Status: computer algebra (exact).
2. **Theorem LS-plane (plane case), complete over `Q`-bar.** A curve on `X_A` (`|A| >= 7`) whose span is a plane is a
   smooth conic of one of two kinds: (I) one of the 32 conics over Carlson's conic, which exist only on the
   six cell sets `T u {d}`, `T` = the complement of a diagonal grid line and `d` one of its cells (up to
   symmetry `7f`, the hourglass, and `7h`); (II) a component of the lift of a plane line meeting the cell lines
   of `A` in exactly three points. No line lies on `X_A`. Every conic of kind (I) needs `sqrt 3`; every conic
   of kind (II) is degenerate (an entry vanishes or two entries are equal) or needs `sqrt(-2)` or
   `sqrt(-1), sqrt(-3)`. The nine-square case reproduces Carlson's 128 conics. Status: written proof,
   unrefereed; independently checked by exact Groebner bases on all 253 coordinate charts of the eight
   seven-cell configurations (computer algebra, exact).
3. **Theorem LS-P3 (curves of degree four spanning a `P^3`), complete over `Q`-bar.** Their plane image is a
   line (lifts of lines with four branch points: genus one) or a smooth conic tangent to five cell lines of
   `A`, and then the span contains the coordinate points of the two other cells. Rational quartics in `P^3`
   occur only as nodal intersections of two quadrics, once (`7g`). The list: 40 + 18 + 1 orbits for seven
   cells, 4 + 2 for eight, and on the nine-square surface exactly Auel-Singer's 16 genus-one curves over
   `m = 0`. **None is defined over `Q` except degenerate ones** (equal-entries lines). Many have positive
   rank over their field of definition (up to rank 4 over `Q(sqrt -2, sqrt -3)`). Status: written proof,
   unrefereed, plus exact enumeration.
4. **Theorem LS-cubic: there is no twisted cubic on any seven-, eight- or nine-square surface.** Every twisted cubic
   would pass through a node over each triple point of `A` (Lemma T2: Pythagorean triples of binary cubics);
   with two grid lines through a common cell this leaves finitely many polynomial systems over `Q(zeta_8)`, all
   inconsistent (exact Groebner bases). Status: written proof, unrefereed, plus exact computer algebra.
   **Consequence:** together with Theorems P and P3, every curve of degree at most 3, and every curve of degree 4
   spanning only a `P^3`, on a seven-, eight- or nine-square surface is listed in `curves.json`; none carries
   infinitely many non-degenerate rational boards. The remaining degree-4 case is the rational normal quartic
   (span `P^4`).
5. **Span `P^4`.** When the restricted quadrics span a net (`s = 3`), the plane image is a line or a conic
   tangent to four cell lines (Proposition LS-P4), so these curves are covered by the conic census of
   `search/low-degree/`. The case `s = 4` (rational normal quartics, elliptic normal quintics) is open here.

No new magic square with seven square entries was found.

## 1. Setting and the span dictionary

`X_A` in `P^(|A|-1)` is cut out by the quadrics `Q_lam = sum_c lam_c x_c^2`, `lam` in the space `V_A` of linear
relations `sum lam_c l_c = 0` (dimension `|A| - 3`). `pi : X_A -> P^2` is given by `(m, S, D)`, which are linear
combinations of the `x_c^2`, so `pi^* O(1) = O(2)`. For an integral curve `C` of degree `e` with plane image
`Gamma` of degree `d`: `2e = deg(C -> Gamma) d`, and `deg(C -> Gamma) = 2^r` with `r` as in Theorem C1 of
`search/low-degree/REPORT.md` (the rank of the group of cell ratios on `Gamma`). Hence

| `e` | genus 0 | genus 1 |
|---|---|---|
| 2 | conic over a line (`r = 2`, `B = 3`), conic over a conic (`r = 1`, `B = 2`), conic over a rational quartic (`r = 0`) | - |
| 3 | rational cubic (`r = 1`, `B = 2`), rational sextic (`r = 0`) | - (plane cubics cannot lie on `X_A`) |
| 4 | conic (`r = 2`, `B = 3`), rational quartic (`r = 1`, `B = 2`), rational octic (`r = 0`) | line (`r = 3`, `B = 4`), conic (`r = 2`, `B = 4`), quartic (`r = 1`), octic (`r = 0`) |
| 5 | rational quintic (`r = 1`), rational decic (`r = 0`) | quintic (`r = 1`), decic (`r = 0`) |

For a linear subspace `L` of dimension `n` let `v_c` be the restriction of `x_c` to `L` and
`Phi_L : V_A -> Sym^2 L^*, lam -> sum lam_c v_c^2`. Then `X_A cap L` is the base locus of `Phi_L(V_A)`; write
`s = dim Phi_L(V_A)`. A curve of degree `e` and genus at most one spans `P^n` with `n <= e` (genus 0) or
`n <= e - 1` (genus 1).

**Charts.** If `C` spans `L` and `B'` is a set of `n + 1` cells with `v_B'` a basis of `L^*`, the coordinates
`y = x_B'` identify `L` with `P^n`, and `x_c = ell_c(y)` for the other cells. Relations supported on `B'` give
diagonal quadrics in `y`; for every other cell `c` an expression `l_c = sum_b alpha_cb l_b` gives the
restricted quadric `ell_c^2 - D_c(y)` with `D_c` diagonal.

**Lemma 3 (pair lemma).** Let `G != 0` be a diagonal quadratic form in `y_1..y_k`, `ell, ell'` linear forms and
`(alpha, beta) != (0, 0)` with `alpha ell^2 + beta ell'^2 = G`. If `alpha beta != 0` and `ell, ell'` are linearly
independent, `G` has exactly two non-zero diagonal entries `i, j` and `ell, ell'` lie in `span(y_i, y_j)`.
Otherwise `G` has exactly one non-zero entry `i` and every `ell` with non-zero coefficient is a multiple of `y_i`.

*Proof.* In the first case the kernel of the left side is `ker ell cap ker ell'` (codimension 2); the kernel of
`G` is spanned by the coordinate vectors `e_k` with `G_kk = 0`. Equality of kernels gives both claims. In the
other case the left side is `sigma ell^2` (rank 1), and a diagonal rank-one form is `g y_i^2`. QED.
*Status: written proof, unrefereed.*

## 2. Conics: Theorem LS-plane

**Lemma 1 (lines).** For `|A| >= 7`, `X_A` contains no line. For `|A| = 6`, `X_A` contains a line exactly when
`A` is the complement `T_+` or `T_-` of a diagonal grid line `i = j` or `i = -j` (32 lines over Carlson's conic
`Gamma_+- : 4(S^2 +- SD + D^2) = 3m^2`, the conic tangent to the six cell lines), or `A` is the union of two
parallel grid lines (16 lines over the equal-entries line `D = 0` or `S = 0` through their triple points).

*Proof.* `pi` restricted to a line `M` is given by binary quadratics, so `pi(M)` is a smooth conic (birationally)
or a line (2:1). In the first case every `l_c` restricts to the square of a linear form, so every cell line of
`A` is tangent to `pi(M)`; dually the points `(1, i, j)` lie on a smooth conic, hence no three are collinear.
The subsets of the 3x3 grid without three collinear points have at most six elements, and the six-element ones
are `T_+` and `T_-` (finite check, `planes.py`, function `six_tangent_conics`). In the second case `M -> ell`
is branched at two points `q1, q2`, and `l_c|ell` pulls back to a square iff its zero is `q1` or `q2`. At most
three cell lines pass through a point, and at most two besides `c0` when `ell` is the cell line of `c0`; so
`|A| <= 6`, with equality only for two disjoint grid lines through `q1, q2`. QED. *Status: written proof,
unrefereed.*

**Theorem LS-plane.** Let `|A| >= 7` and `C` an integral curve on `X_A` whose span `L` is a plane. Then `C = X_A cap L`
is a smooth conic and exactly one of the following holds.

- **(I)** `|A| = 7`, `A = T_+- u {d}`, `e_d` lies in `L`, and `C` is a component of the preimage of one of the 32
  lines of the K3 surface `X_(A minus d)`; its plane image is `Gamma_+-`, covered twice. For each such `A` the 32
  conics form one orbit of the covering group and are defined over `Q(sqrt 3)`, none over `Q`.
- **(II)** `pi(C)` is a line `ell` that meets the cell lines of `A` not containing it in exactly three points, and
  at most one cell line of `A` contains `ell`. `C` is a component of `pi^(-1)(ell)`; the `2^(k'-3)` components
  (`k'` = cells not vanishing on `ell`) form one orbit, defined over `Q(sqrt kappa)` for the ratios `kappa` of
  restrictions of cell forms with a common zero on `ell`.

*Proof.* Since `X_A` contains no line, `s >= 1`; two independent conics in `L` containing `C` would share a line,
so `s = 1` and `X_A cap L = C` is a conic, smooth as it contains no line. At most one `v_c` vanishes (two would
force `pi(C)` into a point). There is a basis `B` of the `v_c` whose cells are not collinear: if every basis
`{c1, c2, c3}` were a grid line, take `c4` with `v_c4 != 0` outside it; some `{c4, ci, cj}` is again a basis,
but `ci, cj` lie on no other grid line. In the chart `y = x_B`, the relations `e_c - sum_k a_ck e_bk`
(`c` outside `B`) form a basis of `V_A`, with restricted quadrics `ell_c^2 - Q_c`, `Q_c = sum_k a_ck y_k^2`, and
`s = 1` gives `ell_c^2 - Q_c = mu_c F`. Here `mu_c != 0`, since `Q_c` has rank at least 2 (`l_c` is not
proportional to any `l_b`). For two cells `c, c'` outside `B`:
`mu_c' ell_c^2 - mu_c ell_c'^2 = mu_c' Q_c - mu_c Q_c'`, a non-zero diagonal form. By Lemma 3 there is an index `k`
with `ell_c(e_k) = ell_c'(e_k) = 0`. Let `U` be the union of these zero sets. A coordinate `k` in the zero set of
`ell_c` kills the off-diagonal entries of row `k` of `F = (ell_c^2 - Q_c)/mu_c`. If `|U| >= 2`, `F` is diagonal,
so every `ell_c^2 = Q_c + mu_c F` is diagonal of rank at most one: each `x_c` vanishes on `L` or is proportional
there to some `x_b`, so `pi(C)` lies in the line `l_c = 0` or `l_c = kappa l_b`; this is (II), and Theorem C1 of the low-degree report
gives `deg(C -> ell) = 4`, `r = 2`, three branch points. If `U = {k}`, all `ell_c` lie in `span(y_i, y_j)`, so
`e_bk` lies in `L` and projecting from it maps `C` onto a line `M` in the coordinates `A minus b_k`; the
relations not involving `b_k` restrict to binary quadrics vanishing on `C`, hence on `M`, so `M` lies on
`X_(A minus b_k)`. By Lemma 1 this forces `|A| = 7` and either (I) or a line over an equal-entries line, which
is again (II). Conversely the listed objects are conics on `X_A` (verified in `planes.py`, `mr_hourglass.py`).
The fields follow from Proposition C2 of the low-degree report. QED. *Status: written proof, unrefereed.*

*Independent check (computer algebra, exact).* `planes_groebner.py` solves, without using the proof, the chart
equations `nu_c (ell_c^2 - Q_c) = ell_c0^2 - Q_c0` with `prod nu_c != 0` over `Q` for every seven-cell configuration
and every non-collinear triple `B` (253 systems), and compares the number of solutions over `Q`-bar (vdim of
the radical) with the number of planes predicted by Theorem LS-plane (32 per kind-(I) conic with `d` in `B`;
`2^(k'-3)` per kind-(II) line whose three zero classes `B` meets once each). **All 253 agree** (171
zero-dimensional systems with the predicted count, 82 empty with prediction 0; `planes_groebner_seven.json`).

**Table LS-plane (one row per orbit; `conics.json`).**

| config | board | kind | plane image | conics | field | boards |
|---|---|---|---|---|---|---|
| 7a | `.XX/XXX/XX.` | II | `D = 0`, `S = 0` | 16 each | Q | equal entries |
| 7a | | II | `m = 0` | 8 | Q(i) | centre entry 0 |
| 7b | `X.X/XXX/XX.` | II | `D = 0`, `S = 0` | 16 each | Q | equal entries |
| 7c | `XXX/XXX/.X.` | II | `D = 0` | 16 | Q | equal entries |
| 7c | | II | `m + S + D = 0` | 8 | Q(sqrt 2) | entry `(1,1)` is 0 |
| 7c | | II | `3m + S + D = 0` | 16 | **Q(sqrt -2)** | non-degenerate |
| 7d | `X.X/.XX/XXX` | II | `D = 0`, `S = 0` | 16 each | Q | equal entries |
| 7d | | II | `2m + S = 0` | 16 | **Q(i, sqrt -3)** | non-degenerate |
| 7e | `X../XXX/XXX` | II | `D = 0`, `S = 0` | 16 each | Q | equal entries |
| 7f | `X.X/XXX/X.X` | **I** | `4(S^2 - SD + D^2) = 3m^2` | 32 | **Q(sqrt 3)** | non-degenerate (Michaud-Rodgers) |
| 7f | | II | `D = 0`, `S = D` | 16 each | Q | equal entries |
| 7f | | II | `m = 0` | 8 | Q(i) | centre entry 0 |
| 7g | `XXX/X.X/XX.` | II | `D = 0`, `S = 0` | 16 each | Q | equal entries |
| 7h | `X.X/X.X/XXX` | **I** | `4(S^2 - SD + D^2) = 3m^2` | 32 | **Q(sqrt 3)** | non-degenerate |
| 7h | | II | `D = 0` | 16 | Q | equal entries |
| 8a | `XXX/XXX/XX.` | II | `D = 0`, `S = 0` | 32 each | Q | equal entries |
| 8b, 8c | | II | `D = 0` | 32 | Q | equal entries |
| 9a | `XXX/XXX/XXX` | II | `D = 0` (and `S = 0`) | 64 each | Q | equal entries: Carlson's 128 conics |

(`7f` here is the column version of the hourglass; Michaud-Rodgers' middle-row version is its image under the
sign change `D -> -D`, `(i, j) -> (i, -j)`, which turns the plane image into `4(S^2 + SD + D^2) = 3m^2`.) **Corollary LS-plane.** No conic on a seven-, eight- or
nine-square surface carries infinitely many rational non-degenerate boards; the non-degenerate conics are
obstructed by the square classes `3` (kind I), `-2` (`7c`) and `-1, -3` (`7d`).

## 3. Curves of degree four spanning a P^3: Theorem LS-P3

A curve of degree 4 spanning `P^3` lies on at most two independent quadrics, and `s <= 1` would put a quadric
surface into `X_A`; so `s = 2` and `X_A cap L` is the base curve of a pencil. Smooth rational quartics in `P^3`
lie on one quadric only and cannot occur; the curves are elliptic quartics and nodal or cuspidal rational
quartics. (For `s = 3`, a curve spanning `P^3` in the base locus of a net is a twisted cubic: section 4.)

**Theorem LS-P3.** Let `|A| >= 7` and `C` an integral curve of degree 4 on `X_A` spanning a `P^3 = L`. Then either
- **(L)** `pi(C)` is a line meeting the cell lines of `A` in `N = 4` points; `C` has genus one and is one of the
  `2^(k'-4)` components of its lift; or
- **(K)** `|A| in {7, 8}`, `L` contains the coordinate points of two cells `b, b'`, and `C` is a component of the
  preimage of a line of `X_A'`, `A' = A minus {b, b'}`, lying over a smooth conic `Gamma` tangent to the cell lines
  of `A'`, with `l_b, l_b'` transversal to `Gamma`. For `|A| = 7`, `X_A'` is the quartic del Pezzo surface of five
  cells no three collinear and `Gamma` is the conic tangent to their five lines; for `|A| = 8`, `A' = T_+-` and
  `Gamma` is Carlson's conic. `C` has genus one if the four points of `Gamma` on `l_b, l_b'` are distinct, genus
  zero (a nodal quartic, the node over the crossing of `l_b, l_b'`) if two coincide.

*Proof.* Choose a basis `B'` of four cells (any four cell forms span the three-dimensional space of linear forms, so exactly one relation
`lam^0` is supported on `B'`, with diagonal quadric `Q_0 != 0`). For cells `c != c'` outside `B'`, `Q_0`,
`ell_c^2 - D_c`, `ell_c'^2 - D_c'` lie in a two-dimensional space, so
`alpha ell_c^2 + beta ell_c'^2 = G` is diagonal with `(alpha, beta) != 0`; `G != 0`, as otherwise
`alpha l_c + beta l_c' = 0`. A rank-two form in four variables has at least two zero diagonal entries, so Lemma 3
gives: one of `ell_c, ell_c'` is a multiple of a coordinate, or both lie in one coordinate plane
`span(y_i, y_j)`. If some `ell_c` is a multiple of `y_b` (or zero), `pi(C)` lies in the line `l_c = kappa l_b`
(or `l_c = 0`) and Theorem C1 gives (L). Otherwise all `ell_c` lie in the same `span(y_i, y_j)`, `L` contains
`e_bk, e_bl` for the other two coordinates, and projecting from them maps `C` onto a line `M` in the
coordinates `A5 = A minus {b_k, b_l}`; the two relations among `A5` restrict to binary quadrics vanishing on `M`,
so `M` lies on `X_A5`. A line on `X_A5` maps to a smooth conic tangent to the five lines (then no three of `A5` are
collinear) or to a line. For `|A| = 8` the remaining six cells form a six-cell surface with a line, so by Lemma 1
they are `T_+-`; for `|A| = 9` the seven remaining cells carry no line, so only (L) occurs. The genus is Theorem
C1 with `r = 2`. QED. *Status: written proof, unrefereed.*

**Enumeration** (`pencils.py`, `pencils.json`; agreeing with the line and conic censuses of
`search/low-degree/` record by record in counts): seven cells: 40 orbits of kind (L) not on a cell line (plus
16 on cell lines of `A`), 18 of kind (K) of genus one and 1 of genus zero (`7g`, plane image
`9D^2 + 16S^2 + 8Sm - 8m^2 = 0`, field `Q(sqrt 2, sqrt 3)`); eight cells: 4 (+3) of kind (L), 2 of kind (K);
nine cells: only the cell line `m = 0`, i.e. **the genus-one curves of degree 4 on the nine-square surface are
exactly Auel-Singer's 16 curves over `m = 0`** (field `Q(i)`). Every record has a Weierstrass model of its
Jacobian, taken from the pencil `Q1, Q2` through the model over `Q` as `Jac(y^2 = det(lam Q1 + mu Q2))` (the
classical binary quartic of a pair of quadrics) and **verified independently for every record by point counts**:
`#Y(F_p) = #E(F_p)` for `p = 101, 103, 107, 109, 113, 127`, counting the points of the `(Z/2)^r`-cover fibre by
fibre (`check_jacobians.py`, `check_jacobians.json`: 0 mismatches), plus PARI `ellfromeqn` on Michaud-Rodgers'
curve. Each record also lists the ranks of the twists by the square classes of its field. Fields of definition occurring: `Q(sqrt 2)`, `Q(sqrt -2)`, `Q(i)`, `Q(sqrt 3)`, `Q(sqrt 6)`,
`Q(sqrt 2, sqrt 3)`, `Q(i, sqrt 2)`, `Q(i, sqrt 3)`, `Q(sqrt -2, sqrt -3)`. **The only records defined over `Q` are lifts
of the equal-entries line `S = D`** (degenerate). Largest ranks over the field of definition: 4 (`7d`, `7e`,
kind K over `Q(sqrt -2, sqrt -3)`).

## 4. Twisted cubics (span P^3, net case)

**Lemma T1.** A twisted cubic `C` on `X_A` is the image of `x_c = q_c(t0, t1)`, binary cubics without a common
zero whose squares satisfy the relations of `A`. No coordinate point `e_d` lies in its span (projecting from it
would put a plane cubic into a plane section of `X_(A minus d)`, which is cut out by conics), and no two
coordinates are proportional on it (the plane image would be a line, and `2e = 6` is not `2^r`).

**Lemma T2 (a node over every triple point).** If `g = (g1, g2, g3)` is a grid line contained in `A`, with `g2`
its middle cell (`l_g1 + l_g3 = 2 l_g2`), then `(q_g1, q_g2, q_g3) = h_g (p1, p2, p3)(a_g, b_g)` with `h_g` a linear
form, `(a_g, b_g)` a basis of linear forms and `p = (a^2 + 2ab - b^2, a^2 + b^2, -a^2 + 2ab + b^2)`. So `C`
passes through a node of `X_A` over the triple point of `g`, at the root `t_g` of `h_g`; two grid lines through
one cell have `t_g != t_g'`.

*Proof.* In the factorial ring `Q-bar[t0, t1]`, `(q_g1 + i q_g3)(q_g1 - i q_g3) = 2 q_g2^2`. With
`h = gcd(q_g1 + i q_g3, q_g1 - i q_g3)` the cofactors are coprime with square product, hence constants times
squares `alpha^2, beta^2`, and `deg h + 2 deg alpha = 3`. If `deg h = 3`, the three cubics are proportional,
excluded by T1. So `h` is linear, `alpha, beta` are independent linear forms, and `(q_g1, q_g2, q_g3)/h` is a
birational parametrisation of the conic `x^2 + z^2 = 2y^2` by binary quadratics, hence `p` composed with a
linear substitution. If `t_g = t_g'` for grid lines `g, g'` sharing a cell, five cell forms vanish at one point
of `P^2`, which is impossible. QED. *Status: written proof, unrefereed.* (This is the triple-point case of
Lemma Theta in `exotic/second/REPORT.md`: rational curves with `r = 0` and plane degree `2 mod 4` must meet
the triple points.)

**Lemma T3 (normal form).** Every seven-cell configuration contains two grid lines `g, g'` sharing a cell `c0`
(checked). Reparametrise so that `(a_g, b_g) = (t0, t1)`. Then `h_g'` divides `p_k(t0, t1)` (`k` = position of
`c0` in `g`), so `h_g'` is one of its two linear factors and `phi` the other; `h_g` differs from `h_g'` (T2) and
from `phi` (otherwise `a_g', b_g'` are dependent and the cells of `g'` proportional). Writing `s1, s2` for the
roots of `p_k'(x, 1)` (`k'` = position of `c0` in `g'`), `a_g' - s1 b_g' = lam h_g`, `a_g' - s2 b_g' = mu phi`,
`lam mu = c_k / c_k'`. Hence the five cells of `g u g'` are determined by the root of `h_g` (chart `h_g = t0 + e t1`
or `h_g = t1`) and `lam`; the two remaining cells `c'` give the conditions "`sum_b alpha_c'b q_b^2` is the square
of a binary cubic `w_c'`". The parametrisation has no base point: a base point can only be the root of `h_g`,
where the cells of `g'` other than `c0` do not vanish. *Status: written proof, unrefereed.*

**Computation.** For each of the eight seven-cell configurations this gives 8 polynomial systems over
`Q(zeta_8)` (two charts, two choices of `h_g'`, two orders of `s1, s2`) in at most 12 unknowns
(`twisted_cubics.py`). A first version without the conditions `h_g != h_g'`, `h_g != phi` returned finite
non-empty solution sets on every configuration; these are exactly the excluded degenerate solutions (a conic
times a base point, or dependent `a_g', b_g'`), and with the two Rabinowitsch conditions they disappear. Modular
census over `F_40961` (`p = 1 mod 8`, so `zeta_8` is in `F_p`): **all 64 systems are inconsistent**
(`twisted_cubics_modp.py`, `twisted_cubics_modp_40961.json`; computer algebra, a census at one prime).
Exact Groebner bases over `Q(zeta_8)` (Singular, `minpoly = a^4 + 1`): for `7a` all 8 systems are inconsistent
(about 3 minutes each on the remote machine; `twisted_cubics_galois_7a.json`). For the other configurations one
system per Galois orbit suffices: the configuration data are rational, and applying an automorphism of
`Q(zeta_8)` to the coefficients of the system for (`h_g'`, order of `s1, s2`) gives the system for the conjugate
choice, with conjugate solutions; the eight systems of a configuration fall into four orbits
(`twisted_cubics.py --galois`). **Every one of these systems is inconsistent** (`7a`: all 8 systems; `7b`..`7h`: the
4 orbit representatives each; `twisted_cubics_galois_*.json`; seconds to minutes per system on the remote
machine). Status: computer algebra (exact). As a control, the same pipeline without the two conditions
`h_g != h_g'`, `h_g != phi` returns the finite non-empty solution sets of the degenerate solutions (for `7a`,
`vdim = 64` over `Q(zeta_8)`, matching the modular count), so it does detect solutions when there are any.

**Theorem LS-cubic.** There is no twisted cubic on any seven-cell surface;
hence none on the eight- and nine-cell surfaces either (projection from a coordinate point maps a twisted cubic
on `X_A` isomorphically onto one on `X_(A minus d)`, by T1). This agrees with the finite-field census of
`search/ff-census/` at root degree 3 and closes its blind spot (fields without primes of degree one above
5, 7, 11, 13), and with Carlson's theorem on the nine-square surface. *Status: written proof (Lemmas T1-T3),
unrefereed, plus exact Groebner computation.*

## 5. Span P^4

**Proposition LS-P4.** Let `|A| = 7` and `C` a curve on `X_A` spanning `L = P^4` with `s = 3`. Then `pi(C)` is a line,
or `L` contains three coordinate points `e_b` and `C` lies over a line of the quadric surface `X_A4`
(`A4` = the other four cells), so `pi(C)` is a conic tangent to the four cell lines of `A4` (or a line).

*Proof.* Chart `B'` of five cells; two diagonal quadrics `Q_0, Q_0'` from the relations inside `B'`, and
`ell_ci^2 - D_ci` for the two other cells. `s = 3` gives `alpha ell_c1^2 + beta ell_c2^2 = G` diagonal and non-zero
as before, of rank at most 2 in five variables; Lemma 3 finishes as in Theorem LS-P3. QED. *Status: written proof,
unrefereed.* Such curves are components of preimages of conics tangent to four cell lines, i.e. of the
`|T| = 4` patterns of the low-degree conic census, which lists all of them with genus at most one.

## 6. Galois orbits and twists (task 4)

By Proposition C2 of the low-degree report the components over a plane curve form one orbit of the covering
group, and Galois acts on them by translation through the characters of the square-class group `kappa`. Board
symmetries preserve `kappa`. Hence an orbit (covering group and board symmetries) has a Galois-stable member iff
`kappa` is trivial, and then every member is defined over `Q`. For the curves of Theorems P and P3 this happens
only over the equal-entries lines `D = 0`, `S = 0`, `S = +-D`, i.e. for degenerate boards; these stable curves do
have rational points (the conics are `P^1` over `Q`, see `conics.json`; the genus-one lifts of `S = D` contain the
point `x = (1, ..., 1)` over `(1:0:0)`, and on `7c` the Jacobian has rank 1 over `Q`), all of them boards with
repeated entries. A curve with group
`kappa` is defined over `Q` on the twisted surface `x_c^2 = kappa_c l_c`, which parametrises boards whose `A`-entries
lie in the prescribed square classes `kappa_c`: for instance Michaud-Rodgers' conics are rational curves on the
twist with classes `(1, 1, 1, 3, 3, 3)` on the six tangent cells (`x_a, x_b, x_c` versus `x_e, x_f, x_g`).

## 7. Consistency checks with other tracks

- **Lines and conics** (`search/low-degree/`, refereed in `reviews/low-degree/`): Theorem LS-plane's kind (II) conics are
  exactly the genus-0 line lifts of the line census (16 / 4 / 1 orbits of (line, cell set) for 7 / 8 / 9 cells,
  plus 3 / 0 / 0 on cell lines of `A`); the kind (I) conics are its genus-0 lifts of Carlson's conics on `7f` and
  `7h`. Theorem LS-P3's records reproduce the 40 / 4 / 0 genus-one line orbits and exactly the conic-census records
  with `r = 2` (18 + 1 for seven cells, 2 for eight). Theorem LS-P3 also *predicts* that every conic lift of degree 4
  has at least five tangent cells; all 21 such census records do, and all genus-one census records with four or
  fewer tangencies have `r = 3` (degree 8).
- **Finite-field census** (`search/ff-census/`): its only lifting survivors are the `Q(sqrt 3)` conics on `7f` and
  `7h` (32 each), i.e. Theorem LS-plane kind (I). Twisted cubics: none, as here.
- **Carlson** (refereed): the conics on the nine-square surface are his 128 conics (lifts of `D = 0` and `S = 0`).
- **Auel-Singer**: their 16 genus-one curves over `m = 0` are, by Theorem LS-P3, all curves of degree 4 spanning a `P^3`
  on the nine-square surface.
- **Theorem F** (`exotic/second/REPORT.md`): every field found here lies in `K_A` (`Q(zeta_8)` for `7a`: fields
  `Q(i)`, `Q(sqrt 2)`, `Q(sqrt -2)`, `Q(i, sqrt 2)`; `Q(zeta_12)` for `7f`: `Q(sqrt 3)`, `Q(i)`, `Q(i, sqrt 3)`;
  `Q(zeta_24)` otherwise). No curve found here needs a field outside `K_A`.
- **Hourglass product-quotient** (`reviews/hourglass-product/`): the 32 conics form one orbit of the covering group,
  so on the minimal resolution all 32 are smooth rational curves with `K.C = 2`, i.e. `(-4)`-curves; in the
  product-quotient model 16 of them are the exceptional curves of the `1/4(1,1)` points. Consistent.

**Side result: points over the field of definition.** A genus-one component `C` of Theorem LS-P3 is defined over
`K = Q(sqrt kappa)`; a `K`-point of `C` needs the two transversal values and the tangency constants in one class of
`K*/K*^2`. A search over rational parameters of the conic (height 60; condition: both transversal values in
`kappa_c0 * <kappa>`) finds `K`-points on the lifts of the five-tangent conics `-9D^2 - 16S^2 + 8Sm + 8m^2 = 0` (`7d`),
`-16D^2 + 8Dm - 9S^2 + 8m^2 = 0` (`7e`, `7h`), all over `K = Q(sqrt 2, sqrt 3)`, where `C` then is an elliptic curve
of rank 1, 2, 3 over `K`: infinitely many magic squares over `K` with seven entries squares in `K`. Points with
rational parameter are rational boards whose seven entries are squares in `K`; the families of such rational
boards are those of `search/low-degree/PART2.md`, item 4. For the lifts over `Q(sqrt 3)` (Carlson's conic; rank 2 on
`7b`, `7d`, `7e`, `8b`) and over `Q(sqrt 6)` no `K`-point with rational parameter was found, and real points do
exist, so the question stays open (Next, item 2). Status: computer algebra (ranks from PARI `ellrank` with equal
bounds, confirmed independently by eclib's `mwrank` for every twist, with generators of positive height:
`check_ranks.py`, `check_ranks.json`; the `K`-points re-checked on the corrected component models
`z_i^2 = kappa_0 f_i`).

**Tags in the sense of `search/low-degree/PART2.md`.** Every obstruction of a line record here is a value of cell
forms at a crossing point (its Lemma F) and every conic record's is a tangency constant (its Lemma T), as computed
there; the only records with trivial classes lie over `S = 0`, `D = 0` or `S = D` (degenerate), in agreement with its
pattern theorem (Theorem P of that report). No curve here has all classes trivial off those lines.

## Statements for Lean

Drafts in `LinearSections.lean.draft` (not built; the Lean track decides):

1. **No three collinear.** The six-cell subsets of the grid with no three collinear are exactly `T_+`, `T_-`; no
   seven-cell subset has no three collinear (finite, `decide`). Core of Lemma 1 and of Theorem LS-plane (I).
2. **Dual conics.** The dual points of `T_-` (`T_+`) satisfy `i^2 - ij + j^2 = 1` (`i^2 + ij + j^2 = 1`) (`decide`).
3. **Carlson's conic is tangent to six cell lines**, with constants 1 and 3 (explicit parametrisation; `ring`).
4. **Michaud-Rodgers' conic** satisfies the hourglass equations (`linear_combination`, coefficients given).
5. **Michaud-Rodgers' quartics lie over `2m + S = 0`** with ratios `-1, 3, -1` (`ring`); together with the
   irrationality of `sqrt 3` and of `i` this is the obstruction.
6. Medium: Lemma 3 (pair lemma) over a field; the exchange argument for bases that are not grid lines; Lemma T2
   (Pythagorean triples of binary cubics over an algebraically closed field). Not elementary: Theorems P and P3
   as stated (they use the genus criterion and projective geometry).

## Next

`PART2.md` continues this report: corrections after review (component models of kind K), the plane check for
eight and nine cells, a `Q(sqrt 3)` family on `7b`, the state of the span-`P^4` case with a web of quadrics, and the
state for resumption. The list below is the list as of part 1, ordered by expected value.

1. **Span `P^4`, case `s = 4`: rational normal quartics and elliptic normal quintics.** Lemma T2 generalises:
   for even root degree `(q_g1, q_g2, q_g3) = h p(a, b)` with `deg h` in `{0, 2}`, so every grid line either is
   met twice or is covered by a double cover of its conic. The same two-grid-line normal form as in T3 should
   give finite systems of the size handled here; elliptic quintics need the genus-one analogue (half-divisor
   classes, see the warning in the bulletin about even contact on curves of positive genus).
2. **`Q(sqrt 3)`-points on the genus-one lifts of Carlson's conic** (rank 2 on Bremner's configuration `7b`):
   decide whether they have `Q(sqrt 3)`-points (real points exist; next local solubility at 2 and 3, then a
   search over `Q(sqrt 3)`), which would give seven-square families over `Q(sqrt 3)` on `7b`.
3. **Independent check of Theorem LS-plane for eight cells** by the same chart Groebner bases (19 unknowns per chart;
   Mac jobs).
4. **Lean:** items 1-5 above.

## Reproduction

All scripts are exact (integers, rationals, number fields); times on a loaded machine.

| command | what | time |
|---|---|---|
| `.venv/bin/python search/linear-sections/mr_hourglass.py` | task 1: Michaud-Rodgers' conic and quartics, Jacobian, twist ranks; writes `mr_hourglass.json` | 1 min |
| `.venv/bin/python search/linear-sections/planes.py` | Theorem LS-plane: six-tangent conics, lines with `N = 3`, all conics; writes `conics.json` | 1 min |
| `SINGULAR=Singular .venv/bin/python search/linear-sections/planes_groebner.py` | independent chart check of Theorem LS-plane, 253 systems; writes `planes_groebner_*.json` (kept as `planes_groebner_seven.json`) | 20 min |
| `.venv/bin/python search/linear-sections/pencils.py` | Theorem LS-P3: lines with `N = 4`, five-tangent conics, Jacobians and twist ranks; writes `pencils.json` | 5 min |
| `SINGULAR=Singular .venv/bin/python search/linear-sections/twisted_cubics_modp.py 40961` | modular census of the twisted-cubic systems | 5 min |
| `SINGULAR=Singular python search/linear-sections/twisted_cubics.py 7a` | exact twisted-cubic systems over `Q(zeta_8)` (`7a`) | 25 min |
| `SINGULAR=Singular python search/linear-sections/twisted_cubics.py --galois 7b 7c 7d 7e 7f 7g 7h` | one exact system per Galois orbit; writes `twisted_cubics_galois_*.json` | 10 min |
| `.venv/bin/python search/linear-sections/check_jacobians.py` | point-count check of every Jacobian in `pencils.json` | 1 min |
| `.venv/bin/python search/linear-sections/make_curves.py` | merges everything into `curves.json` | seconds |

`ls_common.py` holds the cells, relations and symmetries; `SINGULAR` is the Singular executable.
