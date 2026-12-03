# The hourglass surface `7f`: set-up, curves of genus at most one, relatives, rational points

Track `hourglass` (continuation of the exotic track), 2026-12-03. Builds on
[`exotic/REPORT.md`](../../exotic/REPORT.md) and its referee report
[`reviews/hourglass-product/REPORT.md`](../../reviews/hourglass-product/REPORT.md) (cited below as *the review*;
its group `G` is used throughout). Scripts: `seven/hourglass/scripts/`, outputs: `seven/hourglass/data/`.

Every statement carries a label (BRIEF rule 8) and is marked **[geom]** (over an algebraic closure of `Q`) or
**[arith]** (over `Q` or a number field).

Representative: the hourglass is `7f` in [`NAMES.md`](../../surfaces/invariants/NAMES.md); we use the
representative releasing grid cells `(1,-1)`, `(-1,1)` (obtained from the canonical one by `D -> -D`), as in the
exotic report and the review.

## Outcome

1. **[geom] Explicit model over `P^1 x P^1`.** `7f` is birational to the abelian `G`-cover
   (`G = Z/4 x Z/2 x Z/2`) of `P^1_{u1} x P^1_{u2}` given by
   `W^4 = (u1-1)(u1^2+u1+1)^3 * u2^3 (u2-1)^3 (u2^2+u2+1)`,
   `s^2 = (u1-w)(u1-1)(u2-w)(u2-1)`, `t^2 = (u1-w^2)(u1-1)(u2-w^2)(u2-1)` (`w^3 = 1`),
   branched along the 4 x 4 grid `u1 in {oo, 1, w, w^2}`, `u2 in {0, 1, w, w^2}` with cyclic inertia of order 4.
   It is the diagonal quotient `(H1 x H2)/G` of the review, written on the base. All its invariants are
   recomputed from the inertia alone (`setup.py`): `g(H_i) = 9`, `p_g = 7`, 24 nodes and 16 points
   `1/4(1,1)` over the 16 crossings, `K^2 = 16`, `c2 = 80`. `written proof, unrefereed` (the review proves the
   same quotient in the factor coordinates; this is its base-coordinate form) + exact computation.
   It corrects a pairing error in an intermediate model of mine (the product `W1 W2` versus `W1/W2`, decided
   by `p_g`: 11 versus 7), recorded in §1.
2. **[geom] Fibres.** On the singular quotient `X' = (H1 x H2)/G`, each of the two isotrivial fibrations has
   exactly four fibres of the form `4 Phi_b`, with `Phi_b` rational, through 4 points `1/4(1,1)` and 6 nodes; the
   `Phi_b` are the 8 rational curves over the centre line `m = 0` (degenerate). All other fibres are copies of `H1`
   resp. `H2` (genus 9). On the resolution these fibres contain exceptional components of multiplicity one, so
   the fibrations of the smooth model have no multiple fibres in the gcd sense (corrected after review:
   `reviews/hourglass-curves/REPORT.md`, defect 1). `written proof, independently refereed`.
3. **[geom] Classification theorem for curves meeting a fibre once.** A curve `D` on `7f` of geometric genus
   `<= 1` whose image in `P^1 x P^1` is a section of one of the two projections (bidegree `(1,d)` or `(d,1)`)
   is one of: the 8 curves over `m = 0`, the 48 rational curves over `S = 0`, `D = 0`, `S + D = 0`, the 16
   non-exceptional conics over `4(S^2+SD+D^2) = 3m^2`, or genus-one curves over six conics defined over
   `Q(sqrt 3)` (§2.3; these six conics are already in the quadratic-conic census of `search/low-degree`, see
   `PART2.md` §4). **[arith]** None carries a
   non-degenerate rational board. Proof: `d <= 4` by Riemann-Hurwitz against the grid (Proposition 2.2);
   exhaustive enumeration of ramification profiles (`profiles.py`); exact solution of the realisable ones
   (`graphs.sage`). `written proof, independently refereed` + exact computation. **The general case (both
   bidegrees `>= 2`) is open**; §2.4 says what is missing; [`PART2.md`](PART2.md) §1-2 records the partial
   enumeration for `2 <= a, b <= 3` and the 24 further genus-one components over the six conics.
4. **[geom] Relatives (task 2).** Exactly three seven-square configurations have a seventh cell whose line
   passes through three nodes of the other six: `7a`, `7c`, `7f` (exhaustive). Their six-line pieces are
   `6k`, `6o`, `6p`, all of Picard number 20. **`7a` has the same product mechanism** (CM by `i` instead of
   `zeta_3`): in the two-row model of [`seven/marks/REPORT.md`](../marks/REPORT.md) its seventh branch curve
   on `E x E` is eight elliptic translates, so `7a` is dominated by a product of two curves. **`7b`
   (Bremner-Sallows):** its seventh branch curve on `E x E` has components of genus `>= 2`, which rules out
   splitting the branching into pullbacks from two elliptic coordinates after any isogeny (the construction used
   for `7f` and `7a`); it does not rule out product domination by other means (wording corrected after review,
   defect 4). `7c`: open (precise test stated). `written proof, independently refereed`.
5. **[arith] Rational points (task 3).** The descent through `H1 x H2` does **not** give unconditional finiteness:
   the cover `H1 x H2 -> 7f` ramifies over the 40 singular points, so rational points near them need twists
   ramified at new primes, and infinitely many twists can occur. What it does prove unconditionally:
   **for every finite set of primes `S` (containing a fixed finite set `S0`), only finitely many primitive rational
   hourglasses have every prime factor of `Delta * gcd(m,S) * gcd(m,D) * gcd(m,S+D)` in `S`, where
   `Delta = 4(S^2+SD+D^2) - 3m^2`** (Theorem 4.1, `written proof, unrefereed`; Faltings + Hermite +
   Chevalley-Weil). Full finiteness needs more than either Bombieri-Lang alone (it confines rational points to
   a proper closed subset, which could contain a curve with infinitely many boards) or a uniform bound per twist
   (infinitely many twists could each contribute): see §4 (corrected after review, defect 5).

No new magic square was found; no search was run.

## 1. Set-up [geom]

**The model.** The review proves `7f ~ (H1 x H2)/G` with `H_i` the `(Z/2)^3`-covers of `E1: v1^2 = u1^3 - 1`,
`E2: v2^2 = u2(u2^3 - 1)` by `h_{1,lambda}^2 = 2(u1-lambda)v1`, `h_{2,lambda}^2 = u2(u2-lambda)v2`
(`lambda^3 = 1`), and `G = <e_lambda, tau>`. The invariant field contains `V = v1 v2` and the ratios
`h_{1,lambda}/h_{2,lambda}`: `e_lambda` changes both signs and `tau` multiplies both roots by `i`, while the
products `h_{1,lambda} h_{2,lambda}` are only invariant after division by the odd function `Psi_z`, as in the
review's root formula. Set `W = h_{2,1}/h_{1,1}` (up to a constant): `W^4` is the displayed product modulo fourth
powers, and `s`, `t` come from the ratios for the other two labels. Its Galois
group over `P^1 x P^1` is `(G x G)/diag ~ G`; the inertia along each grid line is (setup.py, in
`Z/4 x Z/2 x Z/2`, acting on `(W, s, t)`):

| line | inertia | line | inertia |
|---|---|---|---|
| `u1 = oo` | (1,0,0) | `u2 = 0` | (3,0,0) |
| `u1 = 1` | (1,1,1) | `u2 = 1` | (3,1,1) |
| `u1 = w` | (3,1,0) | `u2 = w` | (1,1,0) |
| `u1 = w^2` | (3,0,1) | `u2 = w^2` | (1,0,1) |

`u2 = oo` is not branched. *Matching* crossings are those where the two inertia elements are inverse:
`(oo,0)`, `(1,1)`, `(w,w)`, `(w^2,w^2)`; all other 12 crossings are *non-matching* (the two cyclic groups of
order 4 meet in the common involution `(2,0,0)`).

**Correction of an intermediate step.** Writing first `W = h_1 h_2` instead of `h_2/h_1` (I had used that `V` is
odd under `(v1,v2) -> (-v1,-v2)`; it is even) gives a different `G`-cover with `p_g = 11` and 16 points of type
`A3`. The eigenform count (setup.py, part 4) separates the two: only `h_2/h_1` gives `p_g = 7`, the value of
every seven-square surface, and it is the one the review's `tau` fixes.

**Local structure** (setup.py, part 2). Over a crossing with inertia `g, g'` the cover is locally
`C^2 / H`, `H = {(a,c) mod 4 : a g + c g' = 0}` acting by `(i^a, i^c)`. Matching crossings: `H = <(1,1)>`, four
points `1/4(1,1)` over each; non-matching: `H = <(2,2)>`, two nodes over each. Total 16 + 24. No pseudo-reflections.

**Factors and invariants** (setup.py, parts 3-4). Restricting to `u2 = const` (resp. `u1 = const`) gives the
`G`-covers `H1 -> P^1_{u1}` (branched over `oo, 1, w, w^2`), `H2 -> P^1_{u2}` (over `0, 1, w, w^2`), each with four
branch points of inertia order 4: `2g - 2 = 16(-2 + 4 * 3/4)`, `g = 9`. Eigen-1-forms per character give
`h^0` tables summing to 9 and `p_g = sum_chi h1(chi) h2(chi) = 7`. Resolution: `K^2 = 32 - 16 = 16`,
`c2 = 16 + 24 * 3/2 + 16 * 7/4 = 80`, `chi(O) = 8`: the seven-square values.

**Fibrations and special fibres** (setup.py, part 5). `7f -> P^1_{u_i}` are the two isotrivial fibrations
(general fibre `H_j`). Over a branch value `b` the fibre is `4 * Phi_b`, `Phi_b = H_j / <g_b>` with `g_b` of order 4:
`g_b` fixes the 4 points over the matching branch value, `g_b^2` fixes all 16 ramification points, so
`16 = 4(2g - 2) + 3*4 + 1*12` gives `g(Phi_b) = 0`. `Phi_b` passes through the 4 points `1/4(1,1)` over the
matching crossing and the 6 nodes over the three non-matching crossings on that line. In the plane these are the
8 rational curves over `m = 0` (the centre `T = -2 v1 v2` vanishes exactly on them; review §2).

**Where everything lives (review's suggestion, adopted).** On the quotient `X' = (H1 x H2)/G`: 24 nodes and 16
points `1/4(1,1)`, all over crossings of the grid. On the smooth minimal model `X~` (= resolution of `X'`, =
resolution of the canonical model `7f subset P^6`): 24 `(-2)`-curves and 16 `(-4)`-curves. On the canonical model
`7f subset P^6`: 24 nodes and 16 embedded conics over `4(S^2+SD+D^2) = 3m^2`. Below, "curve on `7f`" means an
integral curve on `X~` other than these 40 exceptional curves, identified with its image on `X'`.

## 2. Curves of geometric genus at most one [geom]

### 2.1 The genus formula

Let `D` be a curve on `X'`, not a fibre component, `Dbar` its image in `P^1 x P^1` (a curve), `nu: C -> Dbar` the
normalisation, `x1, x2` the two coordinates on `C`. For a point `y` of `C` set
`m_y = e1(y) gamma(x1(y)) + e2(y) gamma'(x2(y))` in `G`, where `e_i(y)` is the local degree of `x_i` at `y` if
`x_i(y)` is a branch value and `0` otherwise. `D` is a component of the restricted `G`-cover of `C`, which is
abelian with inertia `<m_y>` at `y`; hence (Riemann-Hurwitz)

    2 g(D~) - 2 = |G_D| ( 2 g(C) - 2 + w(D) ),     w(D) = sum_y (1 - 1/ord m_y),

with `G_D` the subgroup generated by the `m_y` (and, if `g(C) = 1`, the global monodromy). So
`g(D~) <= 1` iff `w(D) <= 2 - 2g(C)`, and `g(C) <= g(D~)`.
Cancellation rules (from the table): at a matching crossing `m = (e1 - e2) gamma`, zero iff `e1 = e2 mod 4`; at a
non-matching crossing `m = 0` iff `e1 = e2 = 2 mod 4` or `e1 = e2 = 0 mod 4`; off the crossings `m = 0` iff
`4 | e`. Every non-zero `m` contributes `1/2` (order 2) or `3/4` (order 4). `written proof, unrefereed`.

**Consequences.** (a) A genus-0 curve over a rational `C` has `w < 2` (e.g. two branch points of order 2, as on
the coincidence graphs, or two of order 4); a genus-1 curve over a rational `C` has `w = 2` exactly. (b) A curve
whose `C` is elliptic has `w = 0`: it meets the grid only at crossings with cancelling contact. (c) Points with
`m_y != 0` over crossings are incidences with the 40 singular points, but not conversely: a cancelling crossing
(e.g. a matching crossing with indices `(1,1)`) can still pass through a point `1/4(1,1)` upstairs.
(Corrected after review: the first version of (a) omitted two points of order 2, and (c) claimed equality;
`reviews/hourglass-curves/REPORT.md`, defect 2.)

### 2.2 The bound for sections

**Proposition 2.2.** If `x1` has degree 1 (the image is a graph `u2 = f(u1)`, `deg f = d`) and `w(D) <= 2`, then
`d <= 4`; likewise with the factors exchanged.

*Proof.* The four points `u1 = b` are the only possible crossings. Call `k` the number of them that cancel (only
at matching crossings with `e2 = 1 mod 4`). Each non-cancelling one and each "bad" point over `B2` off the
crossings (`4` not dividing `e2`) contributes at least `1/2`, so the number of bad points is at most `k`. Riemann-
Hurwitz for `f` gives `#f^{-1}(B2) >= 2d + 2`; good points off the crossings have `e2 >= 4`, so
`#f^{-1}(B2) <= 4 + (4d - k - #bad)/4 + #bad <= 4 + d + k/2 <= 6 + d`. Hence `d <= 4`. ∎ (`written proof, unrefereed`.)

`profiles.py` enumerates every profile (images and ramification of the four points `u1 = b`, partitions over
`B2`) with Riemann-Hurwitz and `w <= 2`, for `d <= 4`, both orientations: `d = 2`: 12 profiles each, all with
`w = 2` (the four branch points pair off into two crossings, the other two branch values are critical values off
the crossings); `d = 3`: one profile each (`f` maps the four branch values to their matching partners and has a
double point over each of the four target values); `d = 4`: none.

### 2.3 The list

**Bidegree (1,1)** (graphs `u2 = mu(u1)` of Moebius maps; `graphs.sage` Part A exact over `Q(zeta6)`, and
`graphs_fast.py` with plane images; outputs in `data/`). A graph has weight `<= 2` only if `mu` sends at least
three branch values of `u1` to branch values of `u2` (otherwise at least four order-4 points). Of the 60 such
Moebius maps exactly 16 have lifts of genus `<= 1`:

| # | `mu` on `oo, 1, w, w^2` | crossings (matching) | weight | lift genus | plane image | in board terms |
|---|---|---|---|---|---|---|
| 4 | three matching, one off `B2` | 3 (3) | 3/2 | 0 | `4(S^2+SD+D^2) = 3m^2` | the 16 non-exceptional Michaud-Rodgers conics, over `Q(sqrt 3)`, blocked by 3 |
| 6 | a bijection onto `B2`, two matching | 4 (2) | 1 | 0 | `S = 0`, `D = 0`, `S + D = 0` (two graphs each) | the 3 x 16 rational components over the coincidence lines: degenerate (review §2) |
| 6 | a bijection onto `B2`, no matching | 4 (0) | 2 | **1** | the quartics `Q_A`, `Q_B`, `Q_C` below (two graphs each) | each quartic is two conics conjugate over `Q(sqrt 3)` |

`Q_A: (2m^2 - 2SD)^2 = 3m^2 (S-D)^2`, `Q_B: (2m^2 + 2S(S+D))^2 = 3m^2(2S+D)^2`,
`Q_C: (2m^2 + 2D(S+D))^2 = 3m^2(S+2D)^2` (exact factorisation, `quartics.py`; the quartic equations were found by
fitting and then verified as products). Each is a pair of smooth conics `2m^2 - 2SD = +-sqrt3 m(S-D)` etc., defined
over `Q(sqrt 3)` and exchanged by conjugation (and by `m -> -m`). On `C_A^+`, parametrised from its point
`(0:1:0)`, the seven cells have odd roots at exactly four points `t = 0, 1, -1, -2/sqrt3` (B = 4) and constant
factors `2 +- sqrt3`, `sqrt 3`: the lifts have genus 1, as the weight says. **[arith]** A rational board on
`C_A^+` is also on its conjugate `C_A^-`, so it lies on `m(S - D) = 0 = m^2 - SD`, which consists of degenerate
points (zero centre or `S = D`); the same holds for `Q_B`, `Q_C`. So these genus-one curves carry no
non-degenerate rational hourglass. They are not new: the six conics are, up to board symmetry and conjugation,
the two `7f` records over `Q(sqrt 3)` of `search/low-degree/census.json` (`PART2.md` §4, exact match). Over each
conic there are eight elliptic components; the graphs account for four, and the other four have both projection
degrees at least 2 (review A2; their bidegrees are in `PART2.md` §1).

**Bidegree (1,2), (2,1)**: none (`graphs.sage` Part B: all twelve admissible profiles in each orientation have no
realising rational function; exact Groebner computation).

**Bidegree (1,3), (3,1)**: none (`degree3.py`). The single admissible profile forces `f = (u-r)^2 / (Q0 + lambda(u^3-1))`
(resp. the analogue with the poles), leaving two parameters `r, lambda` and three conditions (a double root of
`(P - cQ)/(u - c)` for `c = 1, w, w^2`). The two resultants in `r` are exact degree-8 polynomials whose gcd over
`Q(zeta12)` is 1, so there is no common solution (`degree3.py`; the same exact gcd was found independently by the
referee, `reviews/hourglass-curves/REPORT.md`). The numerical root comparison of the first version is superseded.

The membership of the six genus-one graphs in `Q_A, Q_B, Q_C` (two graphs each) is an exact polynomial identity
over `Q(sqrt -3)` (`genus1_graphs_exact.py`).

**Bidegree (1,4), (4,1)** and higher `d`: none (Proposition 2.2 and the profile enumeration).

**Together with the fibres**, the curves of geometric genus `<= 1` on `7f` whose image in `P^1 x P^1` meets a
general fibre of one of the two fibrations at most once are exactly: the 8 rational curves over `m = 0`, the
48 rational curves over `S = 0`, `D = 0`, `S + D = 0`, the 16 non-exceptional conics over
`4(S^2+SD+D^2) = 3m^2`, and the genus-one curves over the six conics `C_A^+-`, `C_B^+-`, `C_C^+-` (plus the 16
exceptional `(-4)`-curves, which are contracted on `X'`). None carries a non-degenerate rational board.
All are defined over `Q(zeta_12)`, as Theorem F of [`exotic/second/REPORT.md`](../../exotic/second/REPORT.md)
requires for negative curves. `written proof, independently refereed` (`reviews/hourglass-curves/REPORT.md`,
which recomputes the 16 graphs and their plane images exactly).

### 2.4 What is missing for the full classification

Curves whose image has both bidegrees `>= 2`. The counting of §2.2 used that one coordinate is a coordinate on
`C`. In general, writing `P_m`, `P_n` for the cancelling branches at matching and non-matching crossings, the
same counting gives `|P_m| >= d1 + d2 + 2 - |P_n| - (w-terms)`, which is compatible with any degrees: high-degree
rational curves through the four matching crossings with many branches are not excluded by Riemann-Hurwitz
alone. What is known from other tracks: Theorem F of [`exotic/second/REPORT.md`](../../exotic/second/REPORT.md)
(refereed) makes the **negative** curves of genus `<= 1` on `7f` finite in number, with `K.Y <= 447` and field of
definition `Q(zeta_12)`; [`surfaces/invariants/PART3.md`](../../surfaces/invariants/PART3.md) gives
`deg C <= 4g - 4 + N_1` on the product-quotient model. So the open part is (a) turning the finiteness of negative
curves into an explicit list, and (b) curves with `Y^2 >= 0` (necessarily singular). Three routes; I need input
for the first two.

1. *A degree bound from Miyaoka.* [`exotic/second/REPORT.md`](../../exotic/second/REPORT.md) item 7 gives
   `K.Y <= 447` for every negative curve `Y` of genus `<= 1` (every smooth one is negative). On `X~`,
   `K = mu^*(F1 + F2) - (1/2) sum E_i` (the `E_i` the sixteen `(-4)`-curves), so
   `K.Y = delta1 + delta2 - (1/2) sum E_i.Y` with `delta_i = |G_D| d_i`. What is missing is a lower bound
   `sum E_i.Y <= c (delta1 + delta2)` with `c < 2` for curves through the quarter points; the trivial one is
   `c = 2` (from `mu^* F1 = 4 Phi_b~ + (the E_i over b)`). With any `c < 2` the bidegree of every negative curve of
   genus `<= 1` is bounded explicitly, and the census of §2.3 extended to that bound finishes the negative
   curves.
2. *Symmetric differentials* (for the geometry track): products `omega_1 omega_2` of 1-forms of the two
   factors give `h^0(S^2 Omega) >= 7` on the smooth part of `X'`; restricted to a non-fibre curve with `n` cone
   points they force a genus-0 curve into a linear span `P^{n-4}` of the canonical `P^6` and a genus-1 curve
   into `P^{n-1}`. **What I need from the geometry track:** whether these (or other `G`-invariant symmetric
   differentials of `H1 x H2`) extend over the 16 `(-4)`-curves with a twist by `-H` (BTVA Proposition 6.4
   form); two such sections with a non-zero resultant would put every curve of genus `<= 1` into an explicit
   curve, i.e. finish the classification.
3. *A Plucker-type count* of branches through the four matching crossings for a rational `Dbar` of bidegree
   `(d1, d2)`, sharp enough to beat the linear growth in `|P_m|`.

## 3. Which other surfaces have such a structure (task 2) [geom]

**3.1 The combinatorial condition** (`other_configs.py`, exhaustive). The hourglass structure came from a seventh
cell `c` whose line passes through three nodes of the six lines of the other cells (equivalently: `c` together
with three disjoint pairs of the other six cells forms three grid lines through `c`). Over all 8 seven-cell
configurations and all choices of `c` this happens exactly for:

| configuration | seventh cell | six-line piece | rho (refereed) |
|---|---|---|---|
| `7f` (hourglass) | centre | `6p` | 20 |
| `7a` | centre | `6k` | 20 |
| `7c` | a grid corner | `6o` | 20 |

All three six-line pieces have Picard number 20, the maximum.

**3.2 `7a` is dominated by a product of curves.** `7a` (grid rows `i = +-1` complete, plus the centre) is, by
[`seven/marks/REPORT.md`](../marks/REPORT.md) Proposition 1 (rows `{-1,1}`, `c = (0,0)`), birational to
`s^2 = f(u) f(v)`, `t^2 = f(u) (phi(u) + phi(v))/2`, `f(u) = u(u^2-1)`, `phi(u) = x([2]A)` for `x(A) = u` on
`E: y^2 = x^3 - x`. On `E x E` (coordinates `A, B` with `x(A) = u`, `x(B) = v`) `f(u) = y(A)^2` is a square, so
`7a` is the quotient by `(A,B) -> (-A,-B)` of the double cover of `E x E` defined by `sqrt(x(2A) + x(2B))`. Its
zeros: `x(2A) = -x(2B) = x(i 2B)`, i.e. `A = +-iB + T`, `T in E[2]`; the numerator factors exactly as
`(u+v)(uv-1)(uv-u+v+1)(uv+u-v+1)` (other_configs.py), four graphs of Moebius maps preserving `{0, +-1, oo}`.
So the branch curve on `E x E` is eight elliptic curves, the translates `A - iB in E[2]` and `A + iB in E[2]`,
and its poles are even. Pull back along the isogeny `psi'(P, Q) = (P + Q, i(P - Q))` (degree 4; `A - iB = 2P`,
`A + iB = 2Q`): the branch curves become `P in E[4]` and `Q in E[4]`, so the double cover becomes
`(C1 x C2)/diag` with `C_i -> E` the double cover branched at the 16 points of `E[4]`, genus 9. Hence `7a` is
dominated by `C1 x C2`, two curves of genus 9, by a map of degree 16 (2 x 4 x 2), and `-1` and the kernel of
`psi'` lift, so the cover is Galois. `written proof, unrefereed` (relies on the marks model, itself unrefereed) +
exact factorisation. Consistency check, not a proof: the 16 points of `W` over `E[2] x E[2]` are nodes of the
branch curve fixed by `sigma`, and `sigma` acts there as `(i, i)`, so the quotient has 24 nodes and 16 points
`1/4(1,1)`, giving `K^2 = 32 - 16 = 16` and `c2 = 16 + 36 + 28 = 80`, the values of `7a`. Since the canonical
model of `7a` has 40 nodes, this predicts 16 further smooth rational `(-2)`-curves on its minimal model, through
the 16 points `1/4(1,1)`; that prediction is not yet checked.

**3.3 `7b` (Bremner-Sallows) is not, through its Kummer model.** In the same model (rows `{0,1}`,
`c = (-1,-1)`) the seventh factor is `2 phi(u) - phi(v) - 1`. In the coordinates `P = 2A`, `Q = 2B` its zero curve
is `x(Q) = 2x(P) - 1`, the graph of a Moebius map sending `0, 1, -1, oo` to `-1, 1, -3, oo`, which does not
preserve the branch set. That curve is a `(Z/2)^2`-cover of the `x`-line branched at five points, genus 2
(`other_configs.py`; on the abscissa lines of the halves its equation splits into two factors of bidegree `(2,2)`;
on `E x E` in the halves there are four components of genus five, review defect 4). Since every component of the
branch curve keeps genus `>= 2` under étale base change, while each component of a branch divisor separated into
pullbacks from two elliptic coordinates is an elliptic translate, **no isogeny splits the branching of `7b`
between two factors**, which is the construction that works for `7f` and `7a`. What fails is what the condition
of 3.1 says: the seventh line passes through only two nodes of the six. This does not exclude product domination
of `7b` by other means (open; no Hodge obstruction checked). (Wording corrected after review.)

**3.4 `7c`: open.** In the analogous coordinates (three arithmetic progressions sharing an END cell instead of the
middle) `7c` is `{phi(P1) + phi(P2) - phi(P3) = 3}` where the hourglass is `{phi(P1) + phi(P2) - phi(P3) = 0}`
(`phi` the degree-4 quotient map of the progression conic, branched at `+-1, oo`). Test: find a Kummer
(abelian-surface) model of the `6o` double plane in which the two rational curves over the corner line are
images of elliptic curves; the decisive computation is the analogue of the cofactor identity.

**3.5 The others.** For `7b`, `7d`, `7e`, `7g`, `7h` no seventh cell has the three-node property, so this
mechanism does not apply. The eight-square surfaces are double covers of these surfaces branched along a further
cell curve that is not of product type; `8b` and the nine-square surface map onto `7f`, `8a` and the nine-square
surface onto `7a`.

**Corollaries for `9a` and `8b`** [geom]. Every integral curve of geometric genus `<= 1` on (the canonical model
of) `9a` or `8b` maps finitely onto such a curve of `7f` (review §2: the maps are finite of degrees 4 and 2), and on
`9a` also onto one of `7a`. Hence on `9a` and `8b`: a curve of genus `<= 1` either lies over one of the 8
rational curves of `m = 0` (degenerate), or over one of the curves of §2.3, or its image in `P^1 x P^1` has both
bidegrees `>= 2`. `written proof, unrefereed`.

## 4. Rational points: what the product structure gives (task 3) [arith]

Fix a number field `K0` over which `H1`, `H2`, the `G`-action and the birational map `(H1 x H2)/G -> 7f` are
defined (the review: `Q(i, sqrt -3, sqrt 2)` suffices), and a finite set `S0` of places containing the archimedean
ones, those above 2 and 3, and the primes of bad reduction of these models.

**Theorem 4.1 (S-integral finiteness; `written proof, unrefereed`).** For every finite set `S` of places of `K0`
containing `S0`, the set of points of `7f(K0)` off the branch locus whose reduction at every place outside `S`
also avoids the branch locus is finite. In board terms: for every finite set of primes `S` containing a fixed
finite set, there are only finitely many primitive integer hourglasses `(m, S, D)` (seven non-zero square cells)
such that every prime factor of `Delta * gcd(m,S) * gcd(m,D) * gcd(m,S+D)`, `Delta = 4(S^2+SD+D^2) - 3m^2`,
lies in `S`.

*Proof.* Off the branch locus `Z` (the 24 nodes and the 16 `(-4)`-curves on `X~`) the quotient map is finite
étale, Galois with group `G`. A point `P in X~(K0) - Z` lifts to `H1 x H2` over `K0bar`; the Galois action on the
fibre defines a class `xi_P in H^1(K0, G)` with `P` in the image of `(H1 x H2)^xi(K0)`. Since `G` acts by
product automorphisms, `(H1 x H2)^xi = H1^xi x H2^xi`. Chevalley-Weil in its local form: if `P` reduces at a
place `p` not in `S0` to a point of the good model away from `Z`, then `xi_P` is unramified at `p`. By Hermite
there are finitely many classes in `H^1(K0, G)` unramified outside `S`; for each, `H1^xi(K0)` and `H2^xi(K0)` are
finite by Faltings (genus 9). For a primitive integer board, the reduction mod `p` meets the 16 `(-4)`-curves only
if its plane point lies on the conic `Delta = 0` mod `p`, and meets the nodes only if it is one of the three
triple points `(0:0:1)`, `(0:1:0)`, `(0:1:-1)` of the centre line mod `p`, i.e. `p` divides `gcd(m,S)`,
`gcd(m,D)` or `gcd(m,S+D)`. ∎

**Why this is not unconditional finiteness.** The cover ramifies over the 40 singular points (codimension two on
`X'`, but along the 40 exceptional curves on `X~`), so the local Chevalley-Weil argument fails exactly at primes
where `P` reduces into `Z`. Points can approach `Z` at arbitrarily many primes (any prime factor of `Delta`), so a
priori infinitely many twists `xi` occur, and Faltings gives finiteness for each twist only. Full finiteness of
rational hourglasses needs (iii) a proof that only finitely many twists carry points on both factors, or
(i') weak Bombieri-Lang for `7f` **together with** a classification showing that no curve in the resulting
proper closed subset carries infinitely many boards. A uniform bound for `#H_i^xi(K0)` per twist is not enough
by itself, since infinitely many twists could each contribute (corrected after review, defect 5; the first
version listed Bombieri-Lang and per-twist uniformity as sufficient on their own). None of these is available
unconditionally. In the opposite direction, the structure gives no reason for Zariski density either.

**Fields (corrected).** The first version of the exotic report claimed a Weil-restriction description over
`Q(sqrt -3)`; it is withdrawn (the review, "Defects" 2). Nothing in this section uses it.

## Reproduce

From the repository root; `nice -n 19` and `timeout` throughout.

| Script | What | Time |
|---|---|---|
| `.venv/bin/python seven/hourglass/scripts/setup.py` | inertia, crossings, genera, `p_g`, Chern numbers, special fibres | < 1 s |
| `.venv/bin/python seven/hourglass/scripts/profiles.py` | admissible profiles for bidegree `(1,d)`, `(d,1)`, `d <= 4` | 1 min |
| `sage seven/hourglass/scripts/graphs.sage` | exact: Moebius graphs (Part A), profile solutions for `d = 2, 3` (Part B), plane images (Part C) | see `data/graphs.out` |
| `.venv/bin/python seven/hourglass/scripts/graphs_fast.py` | floating-point Part A with plane images by fitting (numerics) | 5 s |
| `.venv/bin/python seven/hourglass/scripts/quartics.py` | exact factorisation of `Q_A, Q_B, Q_C`; cell classes on `C_A^+` | 2 s |
| `.venv/bin/python seven/hourglass/scripts/genus1_graphs_exact.py` | exact: the six genus-one graphs lie on `Q_A, Q_B, Q_C` | 1 min |
| `.venv/bin/python seven/hourglass/scripts/degree3.py` | the degree-3 profiles: exact resultants and their gcd over `Q(zeta12)` | 3 min |
| `.venv/bin/python seven/hourglass/scripts/other_configs.py` | three-node configurations; `7a`, `7b` factorisations | < 1 s |

## Statements for Lean

1. The inertia table and the crossing types: finite computations in `Z/4 x Z/2 x Z/2` (`decide`).
2. Proposition 2.2's inequality chain is elementary arithmetic once the Riemann-Hurwitz input is stated as a
   hypothesis; the profile enumeration is a finite check.
3. `7a`: the factorisation `(u^2+1)^2 v(v^2-1) + (v^2+1)^2 u(u^2-1) = (u+v)(uv-1)(uv-u+v+1)(uv+u-v+1)`,
   a `ring` identity.
4. The three quartic identities `Q_A = (2m^2-2SD)^2 - 3m^2(S-D)^2` etc. (`ring`), and the degeneracy of the
   rational points on `Q_A`: `m(S-D) = 0` and `m^2 = SD` imply a zero cell or `S = D` (elementary).

## Next (by expected value)

1. **Close §2.4**: bound the number of branches through the four matching crossings for a curve of bidegree
   `(d1, d2)` with `d1, d2 >= 2` (Plucker and the cancellation rules), or turn the span statement from the
   `S^2 Omega` sections into a degree bound. Either gives a complete classification on `7f`, hence constraints on
   `8b` and `9a`. One agent, `complex`.
2. **`7a` in detail**: compute its quotient data and run §2 there; with `7f` it would cover both surfaces under
   `9a`. On the literature lead (Bauer-Catanese-Grunewald-Pignatelli 2012, §6.7): if their surface is
   `(F x F')/(Z/4)^2` with `F, F'` of genus 3, its universal cover is `(F x F')/H` with `|H| = 2`; with
   `K^2 = 16`, `c2 = 80` Noether then forces 48 nodes (`e = (16 - n)/2 + n` and `c2 = e + n`), while seven-square
   surfaces have 16, 24, 32 or 40. So under that reading it is not a seven-square surface; check against the exact
   construction. My product structure for `7a` uses genus-9 curves and has non-canonical points, consistent with
   this.
3. **`7c`**: find the Kummer model of `6o` (rho = 20) and test the corner line.
4. **Twists**: compute which classes `xi in H^1(K0, G)` can have points on both factors locally everywhere
   (a finite local computation per prime); if only finitely many survive, Theorem 4.1 becomes full finiteness.
