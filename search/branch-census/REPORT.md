# Branch-pattern census of low-genus curves on the seven- and eight-square surfaces

Track `branch-census` (Stage III). Status labels as in the repository README.

## Outcome

1. **Set-up (§2).** For a cell set `A` (`|A| >= 4`) and a plane curve `B` of degree `d`, "some component of the
   lift of `B` to `X_A` has genus at most one" is reduced to finitely many polynomial systems: rational
   `B~` with at most four *branch places* whose masks (sets of kept cells of odd order) satisfy the
   parity, contact and delta conditions (P1)-(P3) (Proposition BC2, Lemmas BC3, BC3'); or `B~` elliptic with
   every cell of even order, which for `d <= 5` means `d = 4` and a choice of one of the four square roots of
   `nu^*O(1)` per cell, at most two cells per root (Theorem BC4). *Written proofs, unrefereed.*
2. **Code, validated (§3).** Our own enumeration and exact Singular systems over `Q` reproduce the nine-cell
   pattern counts of the heights attack in degrees 3-5, its nine-cell results in degrees 1-3 (only the 128
   conics are of genus 0), and the rational relation quartic `012` on six cells; in degrees 1, 2 and for
   elliptic quartics they agree exactly with the independent `search/low-degree` census (65 lines, 38 + 14
   conics, one quartic), including the square classes.
3. **Degrees 1-3: complete for all eight seven-cell and three eight-cell configurations.** Lines and conics
   as in `search/low-degree`. **No curve of genus at most one has a plane cubic as image** (Theorem BC6: all
   1,228 seven- and eight-cell cubic systems are the unit ideal over `Q`). *Computer algebra (exact).*
4. **Elliptic quartics: complete.** Exactly one pair (quartic, `|A| >= 7`) up to symmetry, the quartic `Phi`
   on `7g` already found by `search/low-degree`; none on eight or nine cells (Theorem BC7, 1,155 systems).
5. **Rational quartics and quintics (`d = 4, 5`): running** (§4.5, §5): 3,898 + 1,711 pattern orbits for
   seven and eight cells in degree 4 (plus 374 on nine cells, which include the 157 four-branch patterns
   left open by the heights attack) and 1,095 + 287 (+ 31) in degree 5. The two-branch and zero-branch
   quartic patterns needed the charts of Lemma BC3'; the runs are queued on the shared compute.

No new magic square with seven square entries was found; every curve found in degrees `<= 3` is either
degenerate or has a lift whose components are not defined over `Q`.

## 1. Setting

Cells `c = (i, j)`, `i, j in {-1, 0, 1}`, carry the forms `l_c = m + iS + jD` on `P^2 = {(m:S:D)}` (layout of
the repository README). For a cell set `A` with `|A| = k >= 4`, `X_A` is the closure of
`{x_c^2 = l_c : c in A}` in `P^(k-1)` and `pi : X_A -> P^2` is Galois with group `(Z/2)^(k-1)`. At most three
cell lines pass through a point; the crossings of the nine lines are 8 triple points and 12 double points.
A *kept triple* of `A` is a concurrent triple of cells contained in `A`. The eight board symmetries act on
`(S, D)` by signed permutations and on cells by the same matrices; configurations are named as in
[`surfaces/invariants/configurations.json`](../../surfaces/invariants/configurations.json)
(`7a`-`7h`, `8a`-`8c`, `9a`), and every record of `census.json` is keyed by its explicit cell list.

Everything below is over an algebraically closed field of characteristic 0 (`Q`-bar) unless stated.

## 2. The reduction (set-up theorems)

Let `Gamma` be an irreducible curve on `X_A`. Then `pi(Gamma)` is a curve `B` (pi is finite). If `B` is the
cell line `l_c` of a cell `c in A`, then `Gamma` lies in `{x_c = 0}`, which over `l_c` is the cover defined by
`A - {c}`; these curves are treated with the lines (§4.1). Otherwise let `d = deg B`, `nu : B~ -> B` the
normalisation, and for `P in B~` and `c in A` let `v_P(c)` be the order of `nu^* l_c` at `P`. A **branch place**
is a place `P` where `v_P(c)` is odd for some `c in A`; its **mask** is `e_P = {c in A : v_P(c) odd}`.

**Theorem BC1 (genus criterion; Theorem C1 of [`search/low-degree`](../low-degree/REPORT.md), restated).**
Let `b` be the number of branch places. All components of `pi^{-1}(B)` are isomorphic, and one (hence
every) component has geometric genus at most one if and only if
- (R) `B~` is rational and `b <= 4`; the genus is then 0 for `b <= 3` and 1 for `b = 4`; or
- (E) `B~` has genus one and `b = 0` (the lift is an unramified cover of `B~`; every component has genus 1).

*Status: written proof, independently refereed* (proof in `search/low-degree/REPORT.md` §2, referee report
[`reviews/low-degree/REPORT.md`](../../reviews/low-degree/REPORT.md); we use only the statement).

**Proposition BC2 (branch patterns).** In case (R) fix a parametrisation `P^1 -> B`, birational, given by
binary forms `(m, S, D)` of degree `d` without common zero, and put `F_c = l_c(m, S, D)` (a non-zero binary form
of degree `d` for `c in A`). Let `P_1, ..., P_b` be the branch places, `e_j` their masks, `L_j` a linear form
vanishing at `P_j`, and `h_c = #{j : c in e_j}`. Then:
1. every mask is non-empty and its lines pass through `nu(P_j)`: a mask is a single kept cell, a pair of
   kept cells (*pinned* at their crossing), or a kept triple (pinned at its triple point);
2. `F_c = kappa_c * prod_{j : c in e_j} L_j * q_c^2` with `kappa_c` a non-zero constant and `q_c` a binary form
   of degree `e_c = (d - h_c)/2`; in particular **(P1)** `h_c = d (mod 2)` for every `c in A`;
3. **(P2)** for every `c in A`, `sum_j low_j(c) <= d`, where `low_j(c) = 1` if `c in e_j`, `= 2` if `e_j` is pinned at
   a crossing `p` with `p in l_c` and `c not in e_j`, and `= 0` otherwise;
4. **(P3)** `sum_p C(k_p, 2) <= (d-1)(d-2)/2`, where `k_p` is the number of masks pinned at the crossing `p`.

Conversely, if binary forms `(m, S, D)` of degree `d` without common zero define a map birational onto its
image and satisfy item 2 for some non-empty masks at `b <= 4` distinct points, then the image `B` has degree
`d`, its branch places are exactly `P_1, ..., P_b` with masks `e_j`, and its lift to `X_A` has genus 0
(`b <= 3`) or 1 (`b = 4`).

*Proof.* (1) A branch place has a non-empty mask by definition. If `c in e_j`, then `F_c(P_j) = 0`, so the
point `nu(P_j) = (m:S:D)(P_j)` (defined: no common zero) lies on `l_c`. At most three cell lines are
concurrent, and two distinct lines meet in one point, so `nu(P_j)` is the crossing of the mask when
`|e_j| >= 2`. (2) By Lemma C0 of the low-degree track (`|A| >= 4`, at most three concurrent lines), every place
where some `F_c` has odd order is a branch place. So `F_c / prod_{c in e_j} L_j` has even order at every point
of `P^1`; a binary form with even orders everywhere is a constant times a square. Comparing degrees gives
`d = h_c + 2 e_c`. (3) If `e_j` is pinned at `p` and `p in l_c`, `c not in e_j`, then `F_c(P_j) = 0` and the order
is even, hence `>= 2`. The orders of `F_c` sum to `d`. (4) Masks pinned at the same crossing `p` belong to
distinct places mapping to `p`, i.e. to distinct branches of `B` at `p`; a point with `k` branches has
`delta_p >= C(k, 2)`, and `sum_p delta_p = (d-1)(d-2)/2 - g(B~) = (d-1)(d-2)/2`. The converse: item 2 makes
`F_c` odd exactly at the zeros of its `L_j`, so the branch places and masks are as prescribed; the image has
degree `d` because the map is birational and base-point free; Theorem BC1 gives the genus (`r >= 1` since
`b >= 1`, and `b = 1` cannot occur: (P1) forces the masks to add up to `0` or `A` in `F_2^A`). QED.
*Status: written proof, unrefereed.*

A **pattern** for `(A, d)` is a multiset of at most four admissible masks satisfying (P1)-(P3). The patterns
are enumerated by [`patterns.py`](patterns.py) and reduced modulo the stabiliser of `A` in the board group.

**Lemma BC3 (the systems).** Fix a pattern `(e_1, ..., e_b)` with pinned masks listed first. By `PGL_2`, put
`P_1, P_2, P_3, P_4` at `t = oo, 0, 1, l` (`l` an unknown, only for `b = 4`). Let `I` be the ideal, in the
unknowns `l`, the coefficients `m_k, S_k, D_k` (`k = 0..d`) of `(m, S, D)` in the affine coordinate `t`, and the
coefficients of `q_c` for the cells with `e_c = 2`, generated by:
- divisibility of `F_c` by `H_c = prod_{c in e_j} L_j` (linear equations: the remainder of the division by the
  monic affine factors `t`, `t - 1`, `t - l`, and the vanishing of the `t^d` coefficient when `c` is in the mask at
  `oo`);
- for the quotient `G_c = F_c / H_c`, a binary form of degree `2 e_c`: nothing if `e_c = 0`; its discriminant if
  `e_c = 1`; the coefficients of `G_c - q_c^2` if `e_c = 2` (`e_c <= 2` for `d <= 5`);
- `F_c(P_j)` for every pinned `e_j` and every `c in A - e_j` with `p_j in l_c` (implied by the others; added
  for speed).

Let `I_sat` be `I` saturated successively by `l`, `l - 1` (if `b = 4`); for every pinned `e_j` by `F_c(P_j)` for
one cell `c in A` not through the crossing `p_j`; by the `3 x 3` minors of the `3 x (d+1)` coefficient matrix of
`(m, S, D)` (for `d >= 2`; for `d = 1` by the coefficient ideal of every `F_c`); and for every singleton mask
`e_j` by the ideal `(m(P_j), S(P_j), D(P_j))`. Then every map of Proposition BC2 with this pattern (after the
normalisation) is a point of `V(I_sat)`. In particular, **if `I_sat` is the unit ideal, no curve of degree `d`
with this pattern exists.**

*Proof.* Such a map satisfies the generators of `I` (item 2 of BC2, with `kappa_c` absorbed: over `Q`-bar
every constant is a square; for `e_c = 1` a binary quadratic is a constant times a square iff its
discriminant vanishes). It lies outside the zero sets of the saturating ideals: `l != 0, 1` (distinct
places); `F_c(P_j) = 0` for `c` not through `p_j` together with `F_a(P_j) = F_b(P_j) = 0` for two cells of the
mask (three independent forms) would make `P_j` a common zero of `(m, S, D)`; the minors vanish exactly when
`m, S, D` are linearly dependent, i.e. when the image lies in a line (for `d >= 2` impossible for a birational
map onto a curve of degree `d`); a common zero of `m, S, D` at a singleton place is excluded. Saturating
`I` by `J` removes only the components of `V(I)` contained in `V(J)`, so points outside `V(J)` survive. QED.
*Status: written proof, unrefereed.*

**Lemma BC3' (charts for `b <= 2`).** For `b = 2` (two equal masks `e` at `oo`, `0`) the torus `t -> rho t`
is still free, and for `b = 0` all of `PGL_2`. Let `|A| >= 7`. (a) `b = 2`: some `c in A - e` has `F_c(1) = 0`
after a torus motion; so the systems with the extra linear equation `F_c(1) = 0`, `c in A - e`, cover all
curves. (b) `b = 0`: with `a` the first cell of `A`, `c2` one of the next three cells and `c3 in A - {a, c2}`,
the 15 systems with `F_a(oo) = F_c2(0) = F_c3(1) = 0` cover all curves. *Proof.* (a) The kept lines through
`nu(0)` or `nu(oo)` other than those of `e` number at most 4 (if `|e| = 1`), 1 (if `|e| = 2`, both places at
the same crossing) or 0 (`|e| = 3`), fewer than `|A - e|`. A cell `c in A - e` missing both points has
`F_c = q_c^2` with a root outside `{0, oo}`, which the torus moves to 1. (b) Let `r1` be a root of `q_a`. At
most two other kept lines pass through `nu(r1)`, so one of the three candidates `c2` misses it; its
roots differ from `r1`; call one `r2`. At most two further kept lines pass through each of `nu(r1)`,
`nu(r2)` besides `l_a`, `l_c2`, so one of the five candidates `c3` misses both; a root `r3` of `q_c3` is
distinct from `r1, r2`, and `PGL_2` moves `(r1, r2, r3)` to `(oo, 0, 1)`. QED. *Status: written proof,
unrefereed.* For `b >= 3` the places themselves fix `PGL_2`; for `d <= 3` no pattern has `b <= 2`
(`d` odd), and the two conic patterns with `b = 2` were solved before the charts were introduced, with the
torus fixed during extraction instead (two coefficients set to 1).

The computation of `I_sat` is an exact Groebner basis computation over `Q` in Singular 4.4.1
([`systems.py`](systems.py), class `PlaneSystem`); "unit ideal" is the exact statement that the reduced
standard basis of `I_sat` over `Q` is `{1}`. When `I_sat` is not the unit ideal, its minimal associated primes
are computed and every prime of projective dimension 0 (the scale of `(m, S, D)` is not fixed) is solved over
`Q`-bar ([`extract.py`](extract.py)): each point is an explicit map over a number field. Maps that are not
birational onto a curve of degree `d` (base points, composites with a map `P^1 -> P^1`) are discarded there;
they belong to lower degrees. A prime of positive projective dimension would be a family of curves; it is
analysed separately (§5).

**Theorem BC4 (elliptic normalisation, `d <= 5`).** Case (E) of BC1 with `d <= 5` occurs only for `d = 4`.
For `d = 4` let `E: y^2 = x0 x1 (x1 - x0)(x1 - n x0)` (`n != 0, 1`), `L = x^*O(2)`, `H^0(L) = <x0^2, x0 x1, x1^2, y>`.
The sections of `L` whose divisor is twice an effective divisor are exactly the squares of sections of the
four square roots of `L`:

    type 0: (a x0 + b x1)^2,     type tau = 1, 2, 3: p^2 g_tau + 2 p r y + r^2 h_tau,

with `(g, h) = (x0 x1, (x1 - x0)(x1 - n x0))`, `(x0 (x1 - x0), x1 (x1 - n x0))`, `(x0 (x1 - n x0), x1 (x1 - x0))`.
A plane quartic `B` with elliptic normalisation and an unramified lift to `X_A` is the image of `E` (for some
`n`) by three sections `(m, S, D)` of `L` with `l_c(m, S, D)` of some type `tau_c` for every `c in A`. One may
take `tau = 0` for the first cell of `A`, the other types up to the relabelling of `{1, 2, 3}`, and **every type
class has at most two cells**; in particular `|A| <= 8`, a seven-cell set splits `2+2+2+1` and an eight-cell
set `2+2+2+2` (105 type assignments in both cases). Saturating the ideal of the relations
`sum r_c sigma_c = 0` by `n(n - 1)` (Rabinowitsch) and by the `3 x 3` minors of three independent kept
sections, a unit ideal excludes the type assignment.

*Proof.* (E) needs every `v_P(c)` even, so `deg B = sum_P v_P(c)` is even: `d` is 2 or 4, and a conic is rational.
For `d = 4`: `nu^* O(1)` has degree 4 on `B~ = E` and the map is given by a 3-dimensional base-point-free
subspace `W` of `H^0(L)`, `L = nu^*O(1)` (base-point free and birational because the image has degree 4). Any
degree-4 line bundle is `x^*O(2)` for the double cover `x` given by a square root `M_0` of it, and `E` can be
written as above with the branch points of `x` at `oo, 0, 1, n`. `div(l_c o nu) = 2 D_c` means
`l_c o nu = s_c^2` with `s_c in H^0(M)`, `2M = L`; the four square roots are `M_0 + tau`, `tau in E[2]`. For
`M_0`, `H^0 = <x0, x1>`. For `tau != 0`: `g_tau` has divisor `2(R + R')` (two ramification points), so
`g_tau = s_g^2` with `s_g in H^0(M_0 + tau)` for the `tau` belonging to the pairing; likewise `h_tau = s_h^2` in
the same space (`R + R' + R'' + R''' ~ L`), and `s_g s_h` has the divisor of `y`, so `s_g s_h = +-y` (sign fixed by
`s_h -> -s_h`). Hence `(p s_g + r s_h)^2` is the displayed form. Choosing the root `M_{c0}` of the first cell
as `M_0` gives `tau_{c0} = 0`; permuting the roots of `f` permutes the three pairings by all of `S_3` (and moves
`n` in its orbit under the anharmonic group, harmless since `n` is an unknown). The sections of type
`tau` lie in `V_tau = Sym^2 H^0(M_tau)`, a 3-dimensional subspace of `H^0(L)` in which the squares form a
smooth conic. `W != V_tau`, since otherwise the map factors through the double cover given by `M_tau`
(image a conic). So `W` meets `V_tau` in a plane, a line of `P(V_tau)`, which meets the conic of squares in
at most two points; distinct cells have non-proportional sections, so at most two cells have type `tau`.
The saturations remove `n in {0, 1}` (singular `E`) and `rank W < 3`. QED.
*Status: written proof, unrefereed.* Implementation: [`elliptic.py`](elliptic.py). The bound "two lines
per class" and the count 105 agree with Lemma Q1(b) of the low-degree track, proved there with the cones of
the pencil of quadrics through `E` in `P^3`.

Base points need no saturation in BC4: a base point of `W` of odd multiplicity would put all kept lines
through one point, and multiplicity `>= 2` leaves `h^0 < 3`.

## 3. Validation

All checks are reproduced by [`validate.py`](validate.py) (items 1-3) and
[`compare_lowdeg.py`](compare_lowdeg.py) (item 4).

1. **Pattern counts on nine cells** equal those of the heights attack (`root_branch_masks.out` at commit
   `3e0565b`, digest item C10/C11), with our own enumeration: degree 3: 148 parity-admissible multisets,
   128 after (P2)-(P3), orbits `{b=4: 26, b=3: 1}`; degree 4: 2645, 2297, `{4: 329, 3: 30, 2: 14, 0: 1}`;
   degree 5: 148, 144, `{4: 30, 3: 1}`.
2. **Nine cells, degrees 1-3** (digest items C2, C3, C6, C8). Degree 1: two pattern orbits; one is the
   unit ideal, the other (masks = the three row triples) gives the line `D = 0`, whose lift has `r = 2`,
   `B = 3`, genus 0: with its image `S = 0` these are the 128 conics of Auel-Singer. Degree 2: all 127
   pattern orbits give the unit ideal (no conic image). Degree 3: all 27 give the unit ideal. The cell
   lines (§4.1) add only `m = 0`, genus 1 (the 16 genus-one curves of Auel-Singer Prop. 3.3). So in plane
   degree at most 3, **the only genus-0 curves on `X_9` are the 128 conics**, as claimed there.
3. **Six cells: the rational relation quartic `012`** (digest §4.3 item 4), which carries the six cells
   of rows 0 and 1 with three pair masks at the row-1 triple point `(-1:1:0)`. For this cell set and
   pattern the system is non-empty and finite; extraction gives exactly two plane quartics:
   `012` itself, `3m^4 + 8m^3S + 6m^2S^2 - S^4 - 6m^2D^2 - 8mSD^2 - 2S^2D^2 - D^4`, and
   `5m^4 + 16m^3S + 18m^2S^2 + 8mS^3 + S^4 - 2m^2D^2 + 2S^2D^2 + D^4`, which is not among the 115 curves
   of `prior/heights/curves.json` (up to the board group) and is not studied further here.
4. **Degrees 1 and 2 against [`search/low-degree`](../low-degree/REPORT.md)** (independent method:
   incidence patterns of tangencies and passages). After reducing both lists to orbits of
   (curve, cell set) under the board group, with `|A| >= 7`: lines **65 = 65** (56 seven-cell, 8 eight-cell,
   1 nine-cell), identical sets and identical lift genera; conics over `Q` **38 = 38** (35 + 3), identical
   sets and genera; conics over quadratic fields 14 (13 + 1) in both. The subgroup of `Q^*/Q^*2` generated
   by the square classes `kappa_n` (field of definition of the lifted components) agrees on all 65 lines and
   on the 16 rational conics whose extracted parametrisation is over `Q` here (for the other 22 the branch
   places are irrational and our parametrisation is over a quadratic field; their classes are taken from the
   low-degree track). No difference.
5. **Elliptic quartics against Theorem Q of `search/low-degree`** (independent method: Lemma Q1 normal
   form): see §4.4.

## 4. Results

Counts are of pattern orbits under the stabiliser of the configuration representative; "unit" means
that `I_sat` is the unit ideal over `Q` (an exact certificate by Lemma BC3); "non-empty" systems were
solved (§2). Per-pattern records, timings and the strategy used are in `census.json`.

### 4.1 Lines (`d = 1`) and the cell lines

Non-cell lines: the systems give, up to the board group, 56 (line, seven-cell set) and 8 (line, eight-cell
set) pairs with a lift of genus at most one (16 + 40 and 4 + 4 of genus 0 + 1), and the single pair `D = 0`
for nine cells; identical to Theorem L of `search/low-degree` (§3 item 4). Each non-empty line system has
projective dimension 0 and gives exactly one line orbit. Every genus-0 one is an equal-entries line
(`S = 0`, `D = 0`, `S = +-D`) or has a non-trivial square class; the non-degenerate ones all have a
non-trivial class (the subgroup of `Q^*/Q^*2` generated by the `kappa_n` is listed per curve in
`census.json`; it is one of `<-1>`, `<-2>`, `<2>`, `<-1,3>`, `<2,3>`, `<-1,2>`).

Cell lines (`B = l_c`, `c in A`; the lift lies in `x_c = 0` and is the cover of `l_c` by `A - {c}`,
[`cell_lines.py`](cell_lines.py)): genus at most one occurs for 30 (configuration, cell) pairs, among
them the centre line `m = 0` on `9a` (genus 1: the 16 curves of Auel-Singer Prop. 3.3) and on `8a`, `8b`
(genus 1); genus 0 occurs three times (`m = 0` on `7a` and `7f`, `m + S + D = 0` on `7c`). All of them carry
only boards with a zero entry.

### 4.2 Conics (`d = 2`)

| configuration | pattern orbits | unit | non-empty | conic orbits (over `Q` / quadratic field) | genus 0 |
|---|---:|---:|---:|---|---|
| 7a | 89 | 86 | 3 | 3 / 0 | - |
| 7b | 283 | 277 | 6 | 4 / 2 | - |
| 7c | 159 | 156 | 3 | 2 / 1 | - |
| 7d | 160 | 157 | 3 | 3 / 0 | - |
| 7e | 286 | 275 | 11 | 8 / 3 | - |
| 7f | 91 | 86 | 5 | 3 / 2 | Carlson's `3m^2 = 4(S^2 - SD + D^2)` (`b = 2`) |
| 7g | 154 | 147 | 7 | 4 / 3 | `8m^2 - 8mS - 16S^2 - 9D^2` (`b = 3`, classes `<2, 3>`) |
| 7h | 156 | 146 | 10 | 8 / 2 | Carlson's conic (`b = 2`) |
| 8a | 257 | 257 | 0 | 0 | - |
| 8b | 259 | 258 | 1 | 1 / 0 | - |
| 8c | 82 | 79 | 3 | 2 / 1 | - |
| 9a | 127 | 127 | 0 | 0 | - |

All conic orbits not listed as genus 0 have genus-1 lifts (`b = 4`). The list coincides with Theorem K of
`search/low-degree` (§3 item 4), including the 13 + 1 quadratic-field orbits; that track shows that none of
the rational ones has a lift with components over `Q` (its `SQUARE-CLASSES.md`, refereed in
`reviews/low-degree/REPORT.md`, which notes that relative to a quadratic conic's own field `kappa` can be
trivial; our own square classes agree wherever our parametrisation is over `Q`, §3 item 4).

### 4.3 Cubics (`d = 3`): none

**Theorem BC6.** For every seven- and eight-cell configuration, no curve of geometric genus at most one on
`X_A` has a plane cubic as image. *Proof:* a smooth cubic has `g(B~) = 1` and odd degree, impossible in
case (E) of BC1; for rational cubics all 983 seven-cell and 245 eight-cell pattern systems
(78, 224, 119, 116, 192, 60, 108, 86 for `7a`-`7h`; 110, 101, 34 for `8a`-`8c`) have `I_sat = (1)` over `Q`.
*Status: computer algebra (exact) on top of BC1 (refereed) and BC2-BC3 (written proofs, unrefereed).* Together with C6 of the
heights attack (all 27 nine-cell patterns, reproduced here) the cubic census is complete for `k = 7, 8, 9`.

### 4.4 Quartics with elliptic normalisation (`d = 4`, case (E))

**Theorem BC7.** Up to the board group, exactly one pair (plane quartic of geometric genus one, cell set
with `|A| >= 7`) has an unramified lift: the quartic

    m^4 - 8m^3 S + 2m^2 S^2 + 8m S^3 + S^4 - 2m^2 D^2 + 8m S D^2 + 14 S^2 D^2 + D^4
      = (m^2 - 4mS - 3S^2 - D^2)^2 - 8 S^2 ((m + S)^2 - D^2)

with configuration `7g` (free cells `(-1, 0)`, `(0, 0)`). No eight-cell set has one, and no nine-cell set
(BC4 allows at most eight cells). *Proof:* for each of the eleven configurations, the 105 type
assignments of BC4 give 1,155 systems in the plane form of [`elliptic.py`](elliptic.py)
(`EllipticPlaneSystem`); 1,154 have `I_sat = (1)` over `Q`, and the one for `7g`, types
`(0, 0, 1, 1, 2, 3, 2)` in the cell order of `census.json`, has two zero-dimensional primes whose eight
points all give this quartic over `Q(n = 2)` ([`extract_elliptic.py`](extract_elliptic.py)).
*Status: computer algebra (exact) on top of BC1 (refereed) and BC4 (written proof, unrefereed).* This is the curve
`Phi` of Theorem Q of `search/low-degree` (their `Phi` with `S -> -S`, the board symmetry taking their free
cells `(0,0), (1,0)` to ours), found there by a different method; the two censuses agree completely. Its
square classes (computed there) are 2, 3 and 6, so it carries no non-degenerate rational board.

### 4.5 Rational quartics and quintics (`d = 4, 5`): in progress

| | seven cells | eight cells | nine cells (validation) |
|---|---:|---:|---:|
| degree 4 pattern orbits | 3,898 | 1,711 | 374 (`b = 4, 3, 2, 0`: 329, 30, 14, 1) |
| degree 5 pattern orbits | 1,095 | 287 | 31 (`b = 4, 3`: 30, 1) |

The pattern counts per configuration are in the `.counts.json` files written by `census_run.py`. Before
the charts of Lemma BC3' the three zero- and two-branch quartic patterns tried on `7a` timed out (60 s per
strategy); with them the systems are fully normalised. Positive-dimensional components are expected in
degree 4 for the patterns of the non-empty conic systems (a conic composed with a base point
`(t - z)^2`, detected by `extract.basepoint_family`) and isolated composites of conics with double covers
of `P^1` (discarded as non-birational); every other positive-dimensional component would be a family of
curves of genus at most one, impossible on a surface of general type, and would be reported. Theorem F of
[`exotic/second`](../../exotic/second/REPORT.md) (negative curves are defined over `Q(zeta_24)`) will be used
as a check on the fields of the solutions.

## 5. Account of completeness

| Degree | Seven cells | Eight cells | Nine cells |
|---|---|---|---|
| 1 | complete: 56 (line, set) orbits, list in `census.json` | complete: 8 | complete: 1 (`D = 0`) |
| cell lines | complete: 25 (configuration, cell) pairs of genus `<= 1` | complete: 4 | complete: `m = 0` |
| 2 | complete: 35 rational + 13 quadratic-field conic orbits | complete: 3 + 1 | complete: none |
| 3 | **complete: none** (983 unit ideals) | **complete: none** (245) | complete: none (27) |
| 4, elliptic | **complete: `Phi` on `7g` only** (840 systems) | **complete: none** (315) | none (BC4) |
| 4, rational | open: 3,898 pattern systems running | open: 1,711 running | open: 374 running |
| 5 | open: 1,095 queued | open: 287 queued | open: 31 queued |

In degree 5 only rational curves matter: case (E) needs `d` even.

"Complete" means: every pattern system of Proposition BC2 / Theorem BC4 for that degree was settled
over `Q` (unit ideal, or solved with all solutions listed), so the curves listed are all curves of
geometric genus `<= 1` on `X_A` with plane image of that degree, under BC1 (refereed) and BC2-BC4 (written
proofs, unrefereed). Every timing is in `census.json`; the largest single system in degrees `<= 3` took 57 s.

Nothing in degrees `<= 3` needed more than the local compute rules. The degree 4 and 5 runs are long only
in total (thousands of systems of seconds each); they run as resumable chunks.

## Reproduction

From `search/branch-census/`, with the project Python (`.venv/bin/python` at the repository root) and the
environment variable `SINGULAR` pointing to Singular 4.4.1 (`tools/`); `sage-python` is Sage 10.10's Python.
All computations are exact; times are single-threaded on a loaded machine.

| command | what | time |
|---|---|---|
| `python arrangement.py` | configurations, orbit counts 16/8/3/1, relation bases | seconds |
| `python patterns.py 7 8 9` | pattern counts for every configuration and `d = 1..5` | 1 min |
| `python validate.py` | §3 items 1-3 | 2 min |
| `python census_run.py --degrees 1,2,3 --rawdir RAW` | all degree 1-3 systems, one JSON line per pattern | 40 min |
| `python elliptic_run.py --rawdir RAW` | the 1,155 elliptic systems | 3 min |
| `sage-python extract_all.py RAW EXT --degrees 1,2` | solutions of the non-empty systems | 10 min |
| `sage-python extract_elliptic.py RAW/7g_ell4.jsonl` | the quartic of BC7 | 1 min |
| `sage-python cell_lines.py > cell_lines.json` | §4.1 cell lines | 1 min |
| `python compare_lowdeg.py EXT` | §3 item 4 | 1 min |
| `python make_census.py RAW EXT cell_lines.json --degrees 1,2,3 --out census.json` | this folder's `census.json` | seconds |
| `python census_run.py --degrees 4 --verbose ...` (then 5) | in progress | hours |

`census_run.py` tries three saturation strategies per system, in this order, each with a 60 s limit:
`pin` (the scale and the values of `(m, S, D)` at the pinned places at `t = oo, 0, 1` fixed by linear
equations, one Rabinowitsch variable for the remaining principal conditions), `rab` (one Rabinowitsch
variable for all principal conditions) and `seq` (successive saturations). All three compute the same
`I_sat` of Lemma BC3 up to the linear normalisation; the strategy used is recorded per pattern.

## Statements for Lean

Elementary or finite enough to formalise now (statements and `ring` proofs, not built here, in
[`BranchCensus.lean.draft`](BranchCensus.lean.draft)):

1. `phi_expand`: the two forms of the quartic of BC7 agree (polynomial identity).
2. `pairings`, `square_of_section`, `type1_coordinates`: the identities behind BC4 (the three pairings
   multiply to `f`; `(p s + r t)^2 = p^2 g + 2 p r y + r^2 h` when `s^2 = g`, `t^2 = h`, `s t = y`; the
   membership and square conditions of type 1; types 0, 2, 3 are analogous).
3. `profile012_on_curve`: the validation quartic `012` (already in the digest's Lean list).

Finite statements worth formalising next (decidable over the 9 cells):
4. Proposition BC2 item 1 in combinatorial form: the admissible masks of a cell set are its singletons, its
   pairs and its concurrent triples (uses the existing `concurrentTriples` and `pair_lines_meet`).
5. The pattern counts of §3 item 1 and of `patterns.py` (a `Finset` enumeration of multisets of at most four
   masks with (P1)-(P3); 128 / 2297 / 144 for nine cells). Large but finite.
6. BC4's bound: at most two cells per type class, as the statement that a plane meets a smooth conic of
   `P^2` in at most two points (Mathlib-level linear algebra).

## Next

1. **Finish degree 4 (rational) and degree 5** for seven and eight cells (running; resumable,
   `census_run.py --retry-timeouts`). Extract and classify every solution; check fields against Theorem F.
2. **Nine cells, degree 4 and 5** (in the same run): settles whether any of the 157 four-branch quartic and
   30 four-branch quintic patterns left open by the heights attack (digest C10, C11) carries a genus-one
   curve on `X_9` (Stage IV input).
3. **Degree 6**, and elliptic sextics (`d = 6`, case (E), half-divisors of degree 3 with the 2-torsion
   classes as in BC4 but `h^0 = 3`): the first degree where `search/low-degree`'s Lemma Q1 no longer
   applies; the census machinery here extends directly (`e_c <= 3`, square conditions by `q_c`).
4. **Rank computations over the fields where `kappa` becomes trivial** (the referee note on quadratic conics:
   seven-square families exist over several quadratic fields): for every genus-1 lift listed in
   `census.json` with components over a quadratic field, the Mordell-Weil rank there (constructive goal
   over number fields; not a board over `Q`).
5. Referee: BC2-BC4 and BC3' (short written proofs), plus a rerun of `validate.py` and one degree-3
   configuration by an independent agent.
