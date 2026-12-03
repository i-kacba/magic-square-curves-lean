# Exotic track: the hourglass surface is a quotient of a product of two curves

Track `exotic`, 2026-12-03. Ranking of ideas and killed ideas: [`IDEAS.md`](IDEAS.md). Scripts: `exotic/scripts/`,
their outputs: `exotic/data/`, Lean proposals: `exotic/lean/HourglassProduct.lean.draft`.

Notation. Cells `l_(i,j) = m + iS + jD`, `(i,j) in {-1,0,1}^2`; dually the cell lines are the 3x3 grid of points
`(i,j)`. The **hourglass configuration** releases the two grid corners `(1,-1)` and `(-1,1)`, i.e. the cells
`m+S-D` and `m-S+D` (middle-left and middle-right of the displayed square); its seven square cells are the
three arithmetic progressions `m-S, m, m+S`, `m-D, m, m+D`, `m-S-D, m, m+S+D`. It is Boyer's configuration
7.I, the "magic hourglass" of Buell and of Michaud-Rodgers (2019), 24 nodes. `X_hg` denotes its seven-square
surface (four quadrics in `P^6`), `X~_hg` its minimal resolution. The known Bremner-Sallows example is **not** on
`X_hg` (it releases `(-1,0)`, `(-1,1)`).

## Outcome

> **Refereed 2026-12-03** ([`reviews/hourglass-product/REPORT.md`](../reviews/hourglass-product/REPORT.md)):
> the geometric statements below are confirmed (with the corrections now applied in this file); the arithmetic
> descent of the first version is **withdrawn**. Where this file and the review differ, the review governs. The
> classification of low-genus curves continues in [`seven/hourglass/`](../seven/hourglass/REPORT.md).

1. **Main result.** `X_hg` is dominated by a product of two curves of genus 9, by an explicit rational map of
   degree 16; more precisely it is birational to a product-quotient surface `(H1 x H2)/G`,
   `G ~ C4 x C2 x C2` of order 16 acting faithfully on each factor. The curves come from two elliptic curves with
   `j = 0`, `E1: v^2 = u^3 - 1` and `E2: v^2 = u(u^3 - 1)` (both over `Q`, twists of each other by `-1`):
   `H_i` is the pull-back under multiplication by 2 of the double cover of `E_i` branched at its four 2-torsion
   points. The explicit group (sign changes of the roots and an order-4 element `tau`) and the invariant-field
   proof are in the review. Status: `written proof, independently refereed` (geometric statement); the
   identities are exact computer algebra and a `ring` identity proposed for Lean. Fields: the map to the
   `(m:S:D)`-plane is over `K = Q(sqrt -3)`, the root map and the group action over `Q(i, sqrt -3)` (with the
   bare root equations `Q(i, sqrt -3, sqrt 2)`), see the review §1 "Fields". As far as we found (searches listed
   below) this structure is not in the literature.
2. **Consequences, all for the one configuration that also sits under the nine-square surface and under the
   corner-released eight-square surface** (both map onto `X_hg` by forgetting cells):
   - every curve of geometric genus <= 1 on `X_hg` meets the branch locus of `H1 x H2 -> X_hg`, which is the
     24 nodes and the 16 exceptional (-4)-curves lying over the conic `4(S^2+SD+D^2) = 3m^2` (written proof,
     unrefereed);
   - the known special curves are recovered structurally: the 8 rational curves over the centre line `m = 0`
     are the reduced special fibres of the two isotrivial fibrations; the curves over the lines `S = 0`,
     `D = 0`, `S + D = 0` are images of graphs of isomorphisms `E1 -> E2` **and of their translates** (16
     rational components over each line; the six origin-preserving graphs give only half of them, review §2);
     Michaud-Rodgers' 32 conics over `Q(sqrt 3)` are the 16 exceptional curves plus 16 images of curves lying
     over four genus-2 curves in `E1 x E2`; their lifts to `H1 x H2` have genus 57 (review §2);
   - `H^2_tr(X~_hg)` embeds in `H^1(H1) (x) H^1(H2)`. The Kummer piece is a singular K3 with CM by
     `Q(sqrt -3)` (refereed); the other six K3 pieces have transcendental rank 3 (Picard number 19, from the
     refereed six-line Picard numbers), not CM of rank 2.
3. **Kummer structure (seed "modular interpretation").** Exactly two six-subsets of the grid lie on a smooth
   conic, `T0 = {(+-1,0),(0,+-1),(1,1),(-1,-1)}` on `i^2 - ij + j^2 = 1` and its mirror image; they are also the
   only six-subsets with no three collinear. So the only smooth six-square K3 (Auel-Singer orbit 3, "Bremner's
   octic K3", rho = 20, 32 lines) is geometrically the Kummer surface of `Jac(C)`, `C: y^2 = z^6 - 1`, and
   `Jac(C)` is `(2,2)`-isogenous over `Q` to `E1 x E2` (geometrically not isomorphic to it; review §3). In the
   rational branch coordinate the genus-2 curve is a quadratic twist of `C` by `c = 3(2 zeta - 1)` and its
   Jacobian is `Q`-isogenous to `Res_{K/Q} E1^(c)` (review §3). Of the seven-square
   configurations containing a conic six-set (the hourglass, and the one releasing the centre and a corner),
   only the hourglass has its seventh line through three nodes of the six lines, which is what produces the
   product structure. (Exact enumeration + classical Kummer geometry.)
4. **The B3 / Deligne-Mostow lead from the owner's earlier squares attack is false as stated**: the cell
   arrangement has 8 triple and 12 double points, B3 has 3 quadruple, 4 triple and 6 double points, so no
   change of coordinates maps one to the other. No uniform Kummer cover of the cell arrangement is a ball
   quotient: `3c2 - c1^2 = n^6 (11n^2 - 38n + 59) > 0` for every `n`. (Exact computation.)
5. **Curves over the two tangent conics never help over Q** (answers the orchestrator's twist/descent
   question (a), (b) for these curves): on `4(S^2+SD+D^2) = 3m^2` the three antipodal pairs satisfy
   `3(m^2-S^2) = (S+2D)^2`, `3(m^2-D^2) = (2S+D)^2`, `3(m^2-(S+D)^2) = (S-D)^2`; every configuration of at
   least seven cells contains one of these pairs, so no twist, Galois conjugate or board symmetry of the
   Michaud-Rodgers conics is a curve with non-degenerate rational points. (Elementary; Lean-ready.)
6. The known example as a point: none of the structures above reaches it (no conic six-set inside its seven
   cells). Negative, recorded in one line.

No new magic square was found; no search for one was run.

## 1. Kummer structure of the conic six-sets

**Enumeration** (`exotic/scripts/arrangement.py`, output `exotic/data/arrangement.out`, exact, < 1 s).
The 84 six-subsets of the grid: exactly two avoid all 8 collinear triples, and both lie on a smooth conic:
`T0` on `x^2 - xy + y^2 = 1` (missing cells `(1,-1)`, `(0,0)`, `(-1,1)`) and its mirror `T0'` on
`x^2 + xy + y^2 = 1`. Dually the six cell lines of `T0` are tangent to the conic `Q*: 4(S^2+SD+D^2) = 3m^2`
(Carlson's conic). For the seventh cell: the centre line passes through **three** nodes of the six-line
arrangement (the antipodal pairs), each missing corner through two. Status: `computer algebra / numerics only`
(finite, Lean-ready).

**Kummer surface.** With `(m, S, D) = (2s0 - s1 + 2s2, 2s0 - s1 - s2, -s0 + 2s1 - s2)` the six cells of `T0`
become constant multiples of `q(t) = s0 t^2 - s1 t + s2` at `t = oo, 2, -1, 0, 1, 1/2`
(`exotic/scripts/kummer_hourglass.sage`), i.e. the plane is `Sym^2 P^1` and the six lines are the tangents to
the discriminant conic at six points. Classically (Hudson; Cassels-Flynn ch. 3) the double plane branched along
six tangent lines of a conic is the Kummer surface of `Jac(C)`, `C: y^2 = s(s-1)(s+1)(s-2)(2s-1)`, and the
`(Z/2)^5`-cover (the six-square K3) is the same Kummer surface mapped by `[2]`. The six points are a regular
hexagon (stabiliser `D6`); in the coordinate `z = (s - zeta6)/(s - zeta6bar)` they are the sixth roots of
unity, so `C ~ y^2 = z^6 - 1` and the centre line becomes `z1 + z2 = 0`, the graph of the involution `z -> -z`.
The two lifts of that involution give `E1 = C/<(z,y)->(-z,y)>: v^2 = u^3 - 1` and
`E2 = C/<(z,y)->(-z,-y)>: v^2 = u(u^3 - 1)`, both `j = 0` (Sage). *Corrected after review:* `E1` and `E2`
are both defined over `Q` and are twists of each other by `-1`; they are not Galois-conjugate. In the rational
coordinate `s` the lift of the involution needs `sqrt(-27)` (`f(mu(s)) / f(s) = -27/64 (s - 1/2)^-6`) because
`C_s` is the twist of `y^2 = z^6 - 1` by `c = 3(2 zeta - 1)`; its two elliptic quotients are `E1^(c)`, `E2^(c)`,
which conjugation interchanges, and `Jac(C_s)` is `Q`-isogenous to `Res_{K/Q} E1^(c)` (review §3). Since the two
conic six-sets are the only six-sets with no collinear triple,
their K3 is the only smooth six-square K3, which Auel-Singer (Table 2, Remark 4.9) call orbit 3 = Bremner's
octic K3 (rho = 20, 32 lines): our identification explains Bremner's 32 lines as the 16 nodes and 16 tropes of
the Kummer configuration. Status: classical theory applied, `written proof, unrefereed`; the coordinates and
`j`-invariants are `computer algebra`.

## 2. The hourglass surface as a product-quotient surface

**Certificate** (`exotic/scripts/hourglass_certificate.py`, sympy, 3 s; output
`exotic/data/hourglass_certificate.out`). Over `K = Q(zeta)`, `zeta` a primitive sixth root of unity, put

    t0 = u1^2 u2 - 2 u1 u2^2 + 1,   t1 = -2 v1 v2,   t2 = -(u1^2 u2^2 + u1 - 2 u2),
    q(Z) = t0 Z^2 - t1 Z + t2,
    (m : S : D) = (t1 : zeta^2 t0 - zeta t2 : -zeta t0 + zeta^2 t2),

a rational map `Phi: E1 x E2 -> P^2`. Checked exactly:

- (A) for every `z` with `z^6 = 1`, modulo the two curve equations,
  `u2 (u1 - z^2)(u2 - z^2) q(z) = -(u2 v1 (z^2 - u2) - z v2 (z^2 - u1))^2`;
  in fact as a polynomial identity (cofactors found by sympy, `ring`-provable, see "Statements for Lean")
  `u2(u1-z^2)(u2-z^2)q(z) + Psi^2 = u2^2(z^2-u2)^2 (v1^2-u1^3+1) + z^2(z^2-u1)^2 (v2^2-u2^4+u2) + u2^2(u1-u2)^2 (z^6-1)`;
- (B) under the displayed coordinates the six cells of `T0` are `kappa_c q(z_c)` with
  `z_c` the sixth roots of unity in the hexagon order `(1,1),(0,1),(-1,0),(-1,-1),(0,-1),(1,0)` and
  `kappa = (-1, zeta^2, zeta, 1, -zeta^2, -zeta)`, and the centre is `m = t1`; the coordinate change has
  determinant `2 zeta - 1 = sqrt(-3)`;
- (C) `Phi` is dominant, of degree 16: a Groebner-basis count gives 16 distinct preimages for two random
  targets (`exotic/scripts/phi_degree.sage`, output `exotic/data/phi_degree.out`).

Hence, modulo squares and constants, the seven hourglass forms pulled back to `E1 x E2` are

    centre  ~  v1 * v2,          cell z  ~  (u1 - z^2) * u2 (u2 - z^2)        (z^2 in {1, w, w^2}),

**each a function of `e1` times a function of `e2`.** Adjoining the square roots factor by factor gives
`H1 = E1( sqrt((u1 - lambda) v1) : lambda^3 = 1 )` and `H2 = E2( sqrt(u2 (u2 - lambda) v2) : lambda^3 = 1 )`,
and `(h1, h2) -> (x_c)` with `x_c = sqrt(kappa_c) sqrt(F_c(h1)) sqrt(G_c(h2)) Psi_c` is a dominant rational map
`H1 x H2 -> X_hg` of degree `64 * 16 / 64 = 16`. Each `H_i -> E_i` is a `(Z/2)^3`-cover: the ratios
`(u - lambda)/(u - lambda')` give the etale cover `[2]: E_i -> E_i`, the remaining generator is branched
exactly at the four 2-torsion points (`(u - lambda) v` has odd order at all of `E1[2]`; on the quartic model of
`E2`, `u (u - lambda) v` has odd order exactly at its four Weierstrass points). So `H_i` is branched over the
16 points of `E_i[4]` and Riemann-Hurwitz gives `g(H_i) = 9`. A slice test confirms the product shape
independently: on `E1 x {e2}` for three values of `e2` the odd part of the divisor of `centre / cell` is exactly
`E1[2]` (`exotic/scripts/product_check.sage`, output `exotic/data/product_check.out`). Status of everything in
this paragraph: `computer algebra / numerics only` (exact) plus Riemann-Hurwitz (`written proof, unrefereed`).

**Quotient structure** (`written proof, independently refereed` in the review's form). The cover
`H1 x H2 -> X_hg` is Galois with group `G ~ C4 x C2 x C2` acting diagonally and faithfully on each factor. The
review gives the explicit generators (the three simultaneous sign changes `e_lambda` of the roots `h_{1,lambda}`,
`h_{2,lambda}`, and `tau: (v_i, h_{i,lambda}) -> (-v_i, i h_{i,lambda})` on both factors, `tau^2 = prod e_lambda`)
and proves that the invariant field is that of `X_hg`; the description by translations and `-1` in the first
version of this paragraph was a sketch and is superseded. `H_i / G = P^1` (the `u_i`-line), branched at the four
(equianharmonic) branch values with cyclic inertia of order 4. Points with non-trivial stabiliser are the
`16 x 16 = 256` pairs of ramification points: pairs with matching labels have scalar inertia of order 4,
the others of order 2, so `X' = (H1 x H2)/G` has 24 nodes and 16 points `1/4(1,1)` (derived from the inertia
in the review, not fitted), and `X~_hg` is its resolution (each `1/4(1,1)` point resolved by a (-4)-curve). Check against the
known invariants of `X~_hg` (four quadrics in `P^6`, `K = O(1)`):
`K^2 = 8 (g1-1)(g2-1)/|G| - 16 = 32 - 16 = 16` and
`c2 = 256/16 + 24 (2 - 1/2) + 16 (2 - 1/4) = 16 + 36 + 28 = 80`, both as they must be. The 16 (-4)-curves are
preimages of 16 of the 32 lines of the Klein model over `Q*`, i.e. 16 of Michaud-Rodgers' 32 conics.

**Consequences.**

- *Every curve of geometric genus <= 1 on `X_hg` passes through the branch locus.* `H1 x H2` contains no curve
  of genus <= 1 (both factors have genus 9), so for such a curve `D` a component `D'` of its preimage has genus
  >= 2 and `D' -> D` must ramify. With the quotient structure: `D` is one of the 16 (-4)-curves, or passes
  through one of the 24 nodes (all over the three triple points `(0:1:0)`, `(0:0:1)`, `(0:1:-1)` of the centre
  line), or meets one of the 16 (-4)-curves. Riemann-Hurwitz sharpens this: a genus-0 curve dominating a factor
  needs at least 4 branch incidences, a genus-1 curve at least 2. (`written proof, unrefereed`.)
- *Upstream position.* The nine-square surface and the eight-square surface with one grid corner released map
  onto `X_hg` (forgetting cells); curves of genus <= 1 map to curves of genus <= 1. A classification on `X_hg`
  therefore constrains Stage IV and one of the three eight-square surfaces.
- *The known special curves, explained.* (i) The two isotrivial fibrations `X' -> H_i/G = P^1` have 4 special
  fibres each, reduced fibre `H_j/<g>` with `g` of order 4 and genus `1 - f/4` (`f` = number of fixed points of
  `g`); `Phi` maps `{T} x E2` and `E1 x {T}` for 2-torsion `T` into `t1 = 0`, the centre line, so these 8 curves
  are the 8 rational curves over `m = 0` (degenerate). (ii) For the six isomorphisms `psi: E1 -> E2`,
  e.g. `psi(u,v) = (1/u, i v/u^2)`, `Phi(graph psi)` lies on `t0 + t2 = 0`, i.e. `S + D = 0`, and the other
  units give `S = 0` and `D = 0` (checked by hand from the formulas): degenerate lines with repeated entries.
  *Corrected after review:* these origin-preserving graphs give 8 of the 16 rational components over each line;
  the other 8 come from translated graphs (for `S + D = 0`: `b = (a-1)/(a+2)` besides `b = 1/a`, review §2).
  (iii) The conic `Q*` is `T^2 - 4FJ = 4(a - b) prod_r (ab + rb + r^2) = 0` on `E1 x E2`: four genus-2 curves;
  its 32 lifts are Michaud-Rodgers' conics (16 exceptional (-4)-curves, 16 images of genus-57 curves in
  `H1 x H2`, review §2).
- *Hodge structure.* `H^2_tr(X~_hg)` embeds into `H^1(H1) (x) H^1(H2)`; `Jac(H_i) ~ E_i x P_1 x P_w x P_w2 x P_0`
  with four 2-dimensional Pryms (the branched intermediate covers `w^2 = (u - lambda) v`, `w^2 = v`, genus 3;
  on `E2` the factor `u` belongs in each branched function).
- *Arithmetic: withdrawn.* The first version claimed that `E1`, `E2` are conjugate over `Q(sqrt -3)` and that
  rational hourglass points correspond to `Q(sqrt -3)`-points on twists of `H1`. This is false as stated: the
  two elliptic equations are over `Q` and are distinct twists over `K` (review §3 and "Defects" 2). Conjugating
  `Phi` does transpose `S` and `D`, but that alone gives no such correspondence. No arithmetic conclusion of this
  report depends on it; what the structure does give over number fields is in
  [`seven/hourglass/REPORT.md`](../seven/hourglass/REPORT.md) §4.

**Point counts** (`exotic/scripts/sextic_traces.py hourglass 110`, output
`exotic/data/sextic_traces_hourglass.out`, exact integers, 17 s). `H^2_tr(X~_hg)` is the sum of the
transcendental parts of the seven K3 double planes `Y_T: y^2 = prod_{c in T} l_c`, `T` = hourglass cells minus
one. With `A_T(p) = #Y_T(F_p) - p^2 - p - 1 = sum chi(prod l_c)`:
- `T = T0` (centre omitted, the Kummer piece): `A_T(p) = 2p` for every `p = 2 mod 3` up to 107, non-zero
  transcendental trace at `p = 1 mod 3` (e.g. `A(13) = 30`, `A(37) = 174`): consistent with a singular K3 with
  CM by `Q(sqrt -3)`.
- The six other pieces (all equal by the hexagon symmetry): `A_T(p) mod p != 0` at primes inert in
  `Q(sqrt -3)` and at primes inert in `Q(i)` (e.g. `A(11) = 14`, `A(23) = 14`, `A(47) = -34`), so the
  transcendental part is not CM of rank 2 by these fields. *Corrected after review:* the first version also
  concluded "not of symmetric-square type, most likely rank 4" from `A_T(5) = 2`; that inference is withdrawn
  (the prime 5 is too small to trust the reduction of the arrangement, and resolution terms were not
  controlled). The pieces are `6h`/`6i` up to symmetry, with refereed Picard number 19, i.e. transcendental
  rank 3 ([`reviews/picard-k3/REPORT.md`](../reviews/picard-k3/REPORT.md)).

## 3. The B3 / Deligne-Mostow claim

The owner's earlier squares attack (paused, Dec 2026; previously unpublished; see `prior/squares/` when the
digest lands) records, without proof: "`(m, a, b) -> (m + a, m - a, b)` turns the displayed nine-line
arrangement into B3; its labelled ball orbifold is commensurable with the Gaussian Picard modular group". For
the nine cell lines this is **false**: intersection lattices are projective invariants, and
`arrangement.py` gives `{double: 12, triple: 8}` for the cell lines (before and after the substitution) against
`{double: 6, triple: 4, quadruple: 3}` for B3. Hirzebruch's formulas (checked on the complete quadrilateral,
`n = 5`, and the Hesse arrangement, `n = 3`, where equality holds, and on Auel-Singer's `c2 = 768`,
`c1^2 = 576` for `n = 2`) give for the Kummer cover of degree `n^8` of the cell arrangement
`c2/n^6 = 13n^2 - 38n + 36`, `c1^2/n^6 = 28n^2 - 76n + 49`, so `3c2 - c1^2 = n^6(11n^2 - 38n + 59) > 0`
(discriminant `-1152`): no uniform weight makes a ball quotient. Status: `computer algebra / numerics only`
(exact; Lean-ready as finite statements). Not checked: non-uniform weights; the product-quotient structure of
section 2 makes that route unnecessary for the hourglass.

## 4. Curves over the tangent conics, for every configuration

On `Q*: 4(S^2+SD+D^2) = 3m^2`: `3(m^2-S^2) = (S+2D)^2`, `3(m^2-D^2) = (2S+D)^2`,
`3(m^2-(S+D)^2) = (S-D)^2` (one-line `linear_combination`s). A configuration of at least seven cells misses at
most two of the four antipodal pairs `{(+-1,0)}, {(0,+-1)}, {(1,1),(-1,-1)}, {(1,-1),(-1,1)}`, hence contains
one of the first three, whose product is a third of a square: two non-zero rational squares are impossible.
The mirror conic `4(S^2-SD+D^2) = 3m^2` is the same with `D -> -D`. So no curve over either conic, in any
Q-form (Galois twist, covering transformation, board symmetry), carries a rational point with those cells
non-zero squares; the restriction-of-scalars locus of question (b) is contained in the finitely many points
where `S+2D`, `2S+D` or `S-D` vanishes. Status: `written proof, unrefereed`, elementary.

## Literature searched (for the novelty claims)

Web searches on 2026-12-03: "magic hourglass of squares surface product of curves quotient"; "three arithmetic
progressions of squares common middle term elliptic curve j-invariant 0 genus 9"; "magic square of squares
Kummer surface genus 2 curve y^2 = x^6 - 1 six lines tangent conic". Read locally: Auel-Singer arXiv:2609.09351v1
(section 4, Table 2, Prop. 4.8, Remark 4.9), Michaud-Rodgers 2019 dissertation (section 5.2), Cain
arXiv:1908.03236 (hourglass, Gaussian integers), the project's `literature/REPORT.md`. None states that the
hourglass surface (or any seven-square surface) is dominated by a product of curves, nor identifies Bremner's
octic K3 as the Kummer surface of `y^2 = z^6 - 1`. Product-quotient surfaces in general: Bauer-Catanese-
Grunewald-Pignatelli, arXiv:0809.3420. Six lines tangent to a conic and Kummer surfaces: Clingher-Malmendier,
arXiv:1704.04884; arXiv:1806.07460.

## Reproduce

All commands from the repository root; heavy ones under `nice -n 19` and `timeout`; Sage 10.10 and the
project's `.venv` (sympy).

| Script | What | Time |
|---|---|---|
| `.venv/bin/python exotic/scripts/arrangement.py` | lattices, B3, Hirzebruch, conic six-sets | < 1 s |
| `sage exotic/scripts/kummer_hourglass.sage` | Sym^2 coordinates, lift of mu, `j(E1) = j(E2) = 0` | 5 s |
| `.venv/bin/python exotic/scripts/hourglass_certificate.py` | identities (A), (B), dominance (C) | 3 s |
| `sage exotic/scripts/product_check.sage` | reduction identity; odd support on three slices | 6 min |
| `sage exotic/scripts/phi_degree.sage` | degree of `Phi` = 16 | 2 min |
| `.venv/bin/python exotic/scripts/sextic_traces.py hourglass 110` | character sums of the seven double planes | 17 s |

## Statements for Lean

Proposed in `exotic/lean/HourglassProduct.lean.draft` (not compiled by this track):

1. `key_identity` — the polynomial identity (A) with explicit cofactors, over any commutative ring; `ring`.
   This is the whole algebraic content of the product structure.
2. `conic_pair_S`, `conic_pair_D`, `conic_pair_SD` — `linear_combination`; and `conic_no_square_pair`, which
   needs `three_mul_sq_eq_sq` (3 is not a rational square; Mathlib's irrationality of `sqrt 3` or a 3-adic
   valuation argument).
3. Finite and decidable: the cell arrangement has 8 triple and 12 double points and B3 has 3 quadruple points
   (so they are not projectively equivalent); exactly two six-subsets of `{-1,0,1}^2` avoid the 8 collinear
   triples, and both lie on smooth conics; the coordinate change (B) and its determinant over `Q(zeta6)`.
4. Hirzebruch arithmetic: `11n^2 - 38n + 59 > 0` for all `n`.

## Next (by expected value)

1. **Classify the curves of genus <= 1 on the hourglass surface through `H1 x H2`.** Make `G` explicit
   (generators on `H1`, `H2`), list the 40 singular points, and bound curves `D' in H1 x H2` with
   `D'/Stab(D')` of genus <= 1 by Riemann-Hurwitz and `Hom(Jac H1, Jac H2)` (both Jacobians split into `E_i`
   and four Pryms; decide which Pryms are isogenous/CM). Finite output either way; it would be the first
   classification on a seven-square surface and feeds the nine-square surface and one eight-square surface.
   Size: one agent, `complex`.
2. **Exact descent for rational hourglasses** (the first version's Weil-restriction sketch is withdrawn, see
   section 2). A correct descent must start from the review's fields (`Q(i, sqrt -3)` for the root map) and the
   Galois action on the root ratios; see `seven/hourglass/REPORT.md` §4 for what holds unconditionally.
3. **Prym decomposition of `Jac(H_i)`** (the six non-Kummer double planes have refereed Picard number 19):
   tells item 1 which correspondences exist.
4. **Same method elsewhere.** The structure came from a cell line through three nodes of a conic six-set; no
   other seven-square configuration has one, but other six-sets give double planes with Shioda-Inose
   structures (rho >= 19 per Auel-Singer's Table 2). Checking which seventh lines pull back to unions of
   elliptic curves there is cheap and would say whether any other configuration is isogenous to a product.
5. Lean: items 1-2 of "Statements for Lean" are immediate.
