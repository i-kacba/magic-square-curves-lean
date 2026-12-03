# Seven-square boards and their elliptic marks

**Outcome.**

1. **The known board lies on no fixed-twist curve of genus ≤ 1.** The Bremner–Sallows board has D-class
   154, and its two D-axis marks are exactly twice the Mordell–Weil basis of `E_154: y² = x³ − 154²x`
   (rank 2). The boards of its configuration with D-class 154 do **not** form a curve in
   `E_154 × E_154`. They are the rational points of a surface `W_154`, a double cover of
   `E_154 × E_154` branched along an explicit curve, of general type.
   - Every curve of genus ≤ 1 on `W_154` lies over an elliptic translate in `E × E`.
   - Through the known board, every such translate defined over `Q` lifts to genus ≥ 5; the small
     directions give genus 5, 9, 21 (Proposition 4.3).
   - A modular sieve at the single prime 37 excludes genus ≤ 1 for **every** rational direction
     (Theorem 4.4).
   - A lattice search over all pairs of points of `2E_154(Q)` with coefficients ≤ 30 finds no other
     board.
2. **Structure** (Proposition 1). On the four seven-square surfaces with two marks on one axis (orbits
   1, 2, 7, 8 of [`prior/heights/REPORT.md`](../../prior/heights/REPORT.md) §4.2), the surface is
   birational over `Q` to
   `{s² = u(u²−1)v(v²−1), t² = u(u²−1)·h(φ(u), φ(v))}`, with `φ` the doubling map.
   - This is a double cover of the Kummer surface of `E_i × E_i` (Picard rank 20).
   - The D-class of a board is the square class of `u(u²−1)`.
3. **Local facts** (Lemma 3.2). On every primitive seven-square board, whatever the configuration,
   `24 | S` and `24 | D`, and all nine values `m + iS + jD` are `≡ 1 mod 24`: the same conclusion as
   for nine squares. A centre floor survives only partially (§3).
4. **Pair Gram identity: proved, but it does not close** (Theorem 2.1). For two marks on one axis it is
   proved prime by prime, with exact dyadic and archimedean terms (checked against PARI to 10⁻¹²).
   - It gives a clean necessary condition (D) for a dependent pair.
   - The known board satisfies its independence criterion, so its pair is provably independent.
   - In general (D) leaves a region where the row contents `gcd(m+iS, D)` are about `√m` or larger.
   - Inside that region, dependent pairs lie on two-mark relation curves, whose lifts computed so far
     have genus 7, 15, 23 (finitely many boards on each, by Faltings).
   - The missing input is an upper bound on the row contents. The nine-square floors do not supply it.
5. **Caro–Garcia-Fritz Theorem 1.2** classifies all curves of genus ≤ 1 on the one-axis surface of a
   **full** axis, which exists only for nine squares. It says nothing about a two-mark axis, where the
   relevant object is the double cover `W` of `E × E`.

Status labels follow BRIEF rule 8: **proved here** (written proof, unrefereed), **computed** (computer
algebra, exact unless stated), **conditional**, **open**. An independent referee has since confirmed
Proposition 1, Theorem 4.4 (with the normalisation step now included), Lemma 3.2, Theorem 2.1 and the
reading of Caro–Garcia-Fritz ([`reviews/seven-marks/REPORT.md`](../../reviews/seven-marks/REPORT.md)). The
labels "proved here" below predate that report; the report's citable statements take precedence.

Coordinates: cells `m + iS + jD`, layout of the README, cell `(i,j)`. A *row* is the line of cells
with fixed `i` (step `D`); its mark is `P_i = (m+iS, ∏_j r_{ij}) ∈ E_D(Q)`. A *column* has fixed `j`
(step `S`) and gives `Q_j ∈ E_S(Q)`. Configurations are numbered 1–8 as in
[`prior/heights/REPORT.md`](../../prior/heights/REPORT.md) §4.2.

## 1. The model for a two-mark axis

**Proposition 1 (proved here; identities computed).** Take a configuration with two complete rows
`i < i'` and one further cell `c` in the third row (orbits 1, 2, 7, 8 after a board symmetry). Put
`φ(u) = (u²+1)²/(4u(u²−1))`, the abscissa of `[2]Q` on `E: Y² = X³ − X` at `X(Q) = u`, and

- rows `{0,1}`, `c = (−1,j)`: `h(X_A, X_B) = 2X_A − X_B + j`, and `(m : S : D) = (φ(u) : φ(v) − φ(u) : 1)`;
- rows `{−1,1}`, `c = (0,j)`: `h(X_A, X_B) = (X_A + X_B)/2 + j`, and
  `(m : S : D) = ((φ(u)+φ(v))/2 : (φ(v)−φ(u))/2 : 1)`.

Then the seven-square surface `X_7` of the configuration is birational over `Q` to

    Y_h:  s² = u(u²−1)·v(v²−1),    t² = u(u²−1)·h(φ(u), φ(v)),

and the D-class of a rational board (`D` modulo `Q*²`) is the square class of `u(u²−1)`.

*Proof.* `φ(u) + k = (u² + 2ku − 1)²/(4u(u²−1))` for `k = ±1`, and `φ(u) = (u²+1)²/(4u(u²−1))`. So
over `(φ(u), φ(v))` each complete row consists of squares times `1/(4u(u²−1))` (resp.
`1/(4v(v²−1))`).

- **Two rows.** All six cells are squares up to one common factor exactly when
  `u(u²−1)v(v²−1)` is a square.
- **Seventh cell.** The seventh cell is `D·h`, and it is a square times a row cell exactly when
  `u(u²−1)h` is a square.
- **Inclusion of function fields.** On `X_7` the functions `u` and `v` are the normalised abscissae of
  halves of the two marks: `u = (a+b)(b+c)/D` for a row with roots `a, b, c`, by Robertson's halving
  (`squares/REPORT.md` of effective-heights-lean, §1). The functions `s`, `t` are products of roots
  divided by powers of `D` of the right degree. So `Q(Y_h) ⊆ Q(X_7)`.
- **Degrees.** Both function fields have degree 64 over the plane: `(u,v) ↦ (φ(u), φ(v))` has degree 16,
  and `s, t` give 4.

The class statement follows from `y² = D·u(u²−1)·(square)` for the half on `E_D`. ∎

The first equation is the Kummer surface `Km(E × E)` (a double cover of `P¹ × P¹` branched along
eight lines), with `E` of `j = 1728`. Its resolution is a K3 surface of Picard rank 20. So `X_7` is a
**double cover of the Kummer K3 surface of `E_i × E_i`**, branched along `t = 0`. Adjoining `√D` gives
`W = {(A', B', w) ∈ E × E × A¹ : w² = h(x(2A'), x(2B'))}`, the halves of the two marks with the
seventh root. `X_7 = W/σ` with `σ(A', B', w) = (−A', −B', −w)`, and `σ` has only isolated fixed
points. The known board is the rational point `(u, v) = (−7/11, 25/11)` of `Y_h` for rows `{0,1}`,
`j = −1`; its class `u(u²−1) = 504/1331` is `154` modulo squares (checked exactly).

## 2. The pair Gram identity

Assume the board is primitive (`gcd(m,S,D) = 1`; Lemma 3.1) with complete rows `i ≠ j` of non-zero
squares; after `D ↦ −D` (which keeps rows) take `D > 0`. Write `M_k = m + kS`,
`X_k = M_k/D`, `g_k = gcd(M_k, D)`, `N_l = m + lD` (the column middles, squares or not),
`κ_p = ½(v_p(S) − max_l min(v_p(S), v_p(N_l)))`, and
`K_S = Σ_p κ_p log p = ½ log(|S| / lcm_l gcd(S, N_l))`. Use `ĥ ~ ½h(x)` and its bilinear form `⟨,⟩`.

**Theorem 2.1 (proved here; checked numerically).**

(a) `ĥ(P_k) = ½ log(M_k/g_k) + ξ(P_k)` with `0 ≤ ξ ≤ ⅓ log 2`.

(b) `2⟨P_i, P_j⟩ = Σ_v A_v + ½(ξ(P_i+P_j) − ξ(P_i−P_j))`, with
`A_v = ¼ log(max(1,|X(P_i+P_j)|_v) / max(1,|X(P_i−P_j)|_v))`, where `X` means `x/D`. The local
terms are:

- at odd `p`, `|A_p| = κ_p log p`;
- at 2, `|A_2| = ½(v₂(S) − 2 + v₂(i−j)) log 2`;
- at the real place, `|A_∞| = ½ log((B + C)/(|X_i − X_j|(X_iX_j + 1)))`, with
  `B = (X_i+X_j)(X_iX_j − 1)` and `C = 2|Y_iY_j|`. Hence
  `|A_∞| < ½ log(2(M_i+M_j)/(|i−j||S|))`.

(c) Consequently `|2⟨P_i,P_j⟩| ≤ K_S + ½ log(2(M_i+M_j)/(|i−j||S|)) − c_{ij} log 2`, where
`c_{ij} = 5/6` if `|i−j| = 1` and `1/3` if `|i−j| = 2`.

(d) **Dependence.** If `P_i, P_j` are dependent in `E_D(Q)`, then

    (D)   √( log(M_i/g_i) · log(M_j/g_j) )  ≤  K_S + ½ log(2(M_i+M_j)/(|i−j||S|)) − c_{ij} log 2
                                            ≤  ½ log((M_i+M_j)/(|i−j|·G_S)) + (½ − c_{ij}) log 2,

with `G_S = lcm_l gcd(S, N_l)`.

*Proof.*

**(a) Height comparison.** By Lemma 3.2, `M_k` is odd and `8 | D`, so `X_k = A/B` in lowest terms has
`A = M_k/g_k` odd and `B = D/g_k` even. Duplication in normalised abscissae is
`[A:B] ↦ [(A²+B²)² : 4AB(A²−B²)]`. For coprime `A, B` the common factor is 4 if both are odd and 1
otherwise, and the reduced output again has odd numerator and even denominator. So from an odd/even
start no duplication cancels anything, and the telescoped limit has no dyadic correction. At the real
place `ξ = Σ_ℓ 4^{−ℓ−1} log(1+w_ℓ²) ∈ [0, ⅓ log 2]` with `w = min(|X|, 1/|X|)`, because the first
form dominates: `(A²+B²)² ∓ 4AB(A²−B²) = (A² ∓ 2AB − B²)²`. Finally `h(X_k) = log(M_k/g_k)` since
`M_k > D` (the cell `(k,−1)` is positive). This is the argument of `squares/THEOREM.md` §2 of
effective-heights-lean; it uses only the parity facts of Lemma 3.2.

**(b) Polarisation.** `P_i ± P_j = 2(A'_i ± A'_j)` are doubles of rational points. They are neither
`O` nor 2-torsion: the abscissae differ, and the rational torsion is `E[2]`. So (a) applies to them,
with no dyadic correction, and `4⟨P_i,P_j⟩ = ĥ(P_i+P_j) − ĥ(P_i−P_j)` gives the displayed identity
with `h(X) = Σ_v log max(1, |X|_v)`.

**Local terms.** Work on `Y² = X³ − X` over `Q_p(√D)`, with `v(p) = 1`. Its formal parameter is
`τ = −X/Y`; a pole of `X` has depth `k = −v(X)/2 = v(τ)`, and `A_p = ½(k₊ − k₋) log p`. Two facts are
used:

1. Because `[−1]τ = −τ` and the formal group law has integral coefficients,
   `v(τ(P±Q)) = v(τ_P ± τ_Q)` when both depths are positive (the law is `(τ₁+τ₂)·unit`).
2. From `τ^{−2} = X − 1/X`, for two poles of equal depth `k`:
   `v(τ_i − τ_j) + v(τ_i + τ_j) = v(X_i − X_j) + 4k`.

**Odd `p`, four cases.** Here `i − j` is a unit.

- `p | D, p | S`. Then `p ∤ m`, so both marks are poles of depth `d/2` with `v(X_i−X_j) = s − d`. The
  two valuations of `τ_i ± τ_j` sum to `s + d`, and the smaller one equals `d/2`: otherwise `2τ_i`
  would be deeper. So `|k₊ − k₋| = s`, and `κ_p = s/2` because the `N_l` are units.
- `p | D, p ∤ S`. Here `M_i − M_j = (i−j)S` is a unit, so at most one of `M_i, M_j` is divisible by `p`.
  - Both units: equal depths `d/2`, `v(X_i−X_j) = −d`, both valuations equal `d/2`, so `A_p = 0`.
  - Otherwise the depths differ (`A_p = 0` by fact 1), or one point is integral; at a prime of good
    reduction a pole plus an integral point is integral, so again `A_p = 0`.
  - In every subcase `κ_p = 0`.
- `p ∤ D, p | S` with `s = v_p(S)`. Both `X` are integral and `v(X_i − X_j) = s`. By the chord
  formula the depths are `(s − v(Y_i ∓ Y_j))^+`. Moreover
  `(Y_i−Y_j)(Y_i+Y_j) = (X_i−X_j)(X_i² + X_iX_j + X_j² − 1)`. Put `l = max_l v(N_l)`; it equals
  `v(f(m/D))` for `f = X³ − X`, since at most one `N_l` is non-unit.
  - `l = 0`: the `Y` are units and `v(Y_i − εY_j) ≥ s` for one sign `ε`, so the depth difference is `s`.
  - `0 < l < s`: the reductions sit on the 2-torsion point `X ≡ −l₀`. The last factor is a unit
    (`3e² − 1 ∈ {−1, 2}`), so the two valuations sum to `s`. Both `Y` have valuation `l/2` (the cell
    `(k, l₀)` has valuation `l` because `iS` is deeper), so the valuations are `l/2` and `s − l/2`,
    and the difference is `s − l`.
  - `l ≥ s`: both valuations are at least `s/2` and sum to `s`, so the difference is 0.
  - In every subcase the difference is `2κ_p`.
- `p ∤ DS`. Then `v(X_i − X_j) = 0`, both depths are 0, and `κ_p = 0`.

**`p = 2`.** All cells are odd and `s, d ≥ 3` (Lemma 3.2). Both marks are poles of depth `d/2`, with
`v(X_i − X_j) = s − d + v₂(i−j)`. The ratio `τ_i/τ_j = x_iy_j/(x_jy_i)` is a rational 2-adic unit
`u`, so exactly one of `v(u−1), v(u+1)` equals 1. Fact 2 then gives depths `d/2 + 1` and
`s + d/2 + v₂(i−j) − 1`.

**Real place.** `X(P_i ± P_j) = (B ∓ C)/(X_i−X_j)²` and `B² − C² = (X_i−X_j)²(X_iX_j+1)²`. For
`X_i, X_j > 1` both sums lie on the identity component, so `X ≥ 1` there, and `0 < C < B`. The bound
uses `B + C < 2(X_i+X_j)(X_iX_j+1)`. These are the computations of `squares/THEOREM.md` §2, there for
nine squares, here re-derived using only the two complete rows.

**(c)** Add the terms. The 2-part of `K_S` is `(s/2) log 2`, since every `N_l` is odd, and
`|½(ξ₊ − ξ₋)| ≤ ⅙ log 2`.

**(d)** Both marks are non-torsion (`h(X) ≥ log 2`), and `ĥ` is positive definite on `E(Q) ⊗ R`. So
dependence means `⟨P_i,P_j⟩² = ĥ(P_i)ĥ(P_j)`; insert (a) and (c), and use `K_S ≤ ½ log(|S|/G_S)`. ∎

**Check** ([`pair_gram.py`](pair_gram.py), computed). On the Bremner–Sallows board (rows 0, 1):

- every local term matches (b) prime by prime;
- the sum equals PARI's pairing `−1.073234723608` to 12 digits;
- (D) reads `10.258 ≤ 6.107`, which is false.

So **its D-axis pair is independent** (proved here, from (D) and exact data; it agrees with PARI's
positive determinant).

**What (D) decides (proved here).** Since `M_i + M_j ≤ 2·max M` and `G_S ≥ 1`, a dependent pair forces
`√(log(M_i/g_i)·log(M_j/g_j)) < ½ log(4 max(M_i, M_j))`.

- **Independence region.** In orbits 1, 2, 7, 8 the pair is independent on every board outside the
  explicit region `R = {(D) holds}`. In particular it is independent whenever both row contents
  satisfy `g_k ≤ M_k^{1/2 − ε}` and `M` is large in terms of `ε`.
- **Inside `R`.** `R` is not empty a priori: it needs a row content of size about `√M` or larger, so
  `D ≥ g_k ≳ √M`.
- **Relation curves inside `R`.** There the pair spans rank 1: `P_i = [α]R`, `P_j = [β]R` with `R` a
  double, so `ĥ(R) ≥ max(K_D^{ij}, 4L_VY(n))`. By (a), `max(α², β²) ≤ (½ log(2M) + ⅓ log 2)/ĥ(R)`,
  a bounded menu once the class or the pair depth grows like `log M`. The board then lies on the
  two-mark relation curve `x([β]P_i) = x([α]P_j)`. On `X_7` these curves have genus
  - 7 for `{α,β} = {1,2}`,
  - 15 for `{1,3}`,
  - 23 for `{2,3}`,

  in all six configurations ([`relation_curves.sage`](relation_curves.sage), computed). So each
  carries finitely many boards by Faltings (ineffective).

**Does it close? No.** The missing bound is an upper bound for the row contents `g_k = gcd(m+kS, D)`
(each is the square of the gcd of a row's roots) of the form `g_k ≤ M_k^{1/2−ε}`. Equivalently, a lower
bound `ĥ(P_k) ≥ (¼ + ε) log M` for one mark of the pair.

The nine-square proof did not need it: it coupled two singular Grams through `K_S` and `K_D`. A
seven-square board has at most one mark on the other axis, so there is no second Gram.

The seven-square analogues of the floors exist (§3), but they point the wrong way:

- the step floor `D ≥ T(e) ≥ e^{3/2}` makes `X_k = M_k/D` small;
- the centre floor bounds `e` from below, not `g_k` from above.

So no available floor closes (D). This is a dead end for the height route alone. The next attempt is
arithmetic on the region `R` (the contents are squares dividing both `D` and a row middle), or the
geometric route of §4.

## 3. Local facts, orbit by orbit

**Lemma 3.1 (primitivity; proved here).** Every rational seven-square board scales, by a rational
square, to an integral board with `gcd(m,S,D) = 1`.

*Proof.* Every configuration contains a complete row and a complete column (table below). So `D` and
`S` are differences of kept cells, and `m = cell(i,j) − iS − jD`; that is, `m, S, D` lie in the
`Z`-span of the seven square cells. If a prime `p` divides `m, S, D`, it divides every cell, hence
every root, so `p²` divides the seven cells and hence `m, S, D`. Divide by `p²`, and repeat. ∎

**Lemma 3.2 (parity and 3-adic facts; proved here, finite parts computed).** For a primitive
seven-square board in any of the 8 configurations:

- `24 | S`, `24 | D`, and `8 | S ± D`;
- all nine values `m + iS + jD` (the two non-square cells included) are `≡ 1 mod 24`;
- in particular the seven roots are prime to 6, and `v₂(S), v₂(D) ≥ 3`, with nothing more forced
  (Bremner–Sallows: `v₂(S) = v₂(D) = 3`).

*Proof.*

- **L1** (three squares in arithmetic progression with difference `d`): `12 | d`; if the roots are
  odd, `24 | d`. This is a residue check modulo 8 and 3.
- **Same residue.** A complete row and a complete column meet in a kept cell. By L1 their entries are
  congruent modulo 4 (the steps are multiples of 4).
- **Not all even.** If all these entries were even, `D` (a difference along the row), `S` (along the
  column) and then `m` would be even, contradicting primitivity. So the entries are odd, and L1 gives
  `8 | D` and `8 | S`; also `3 | S, D`.
- **Every cell.** Hence `m + iS + jD ≡ m` modulo 24 for every cell, and `m` is congruent to an odd
  square prime to 3 (if 3 divided the row entries, it would divide `m, S, D`). So every cell is
  `≡ 1 mod 24`.

[`parity_lemmas.py`](parity_lemmas.py) checks L1, and the conclusion modulo 48 for every choice of row
and column. ∎

**Further facts per configuration** (computed by enumeration; floors proved here).

| Orbit | Omitted cells | Complete rows / columns | Centre | Surviving opposite pairs (offsets) | Centre floor |
|---:|---|---|---|---|---|
| 1 | `(−1,−1),(−1,0)` | rows 0, 1 / col 1 | kept | `D`, `S−D` | `e ≥ 25` |
| 2 | `(−1,−1),(−1,1)` | rows 0, 1 / col 0 | kept | `S`, `D` | `e ≥ 25` |
| 3 | `(−1,−1),(0,0)` | row 1 / col 1 | omitted | `S`, `D`, `S−D` | none (`m` not a square) |
| 4 | `(−1,−1),(0,1)` | row 1 / col 0 | kept | `S`, `S−D` | `e ≥ 25` |
| 5 | `(−1,−1),(1,1)` | row 0 / col 0 | kept | `S`, `D`, `S−D` | `e ≥ 65` |
| 6 | `(−1,0),(0,−1)` | row 1 / col 1 | kept | `S+D`, `S−D` | `e ≥ 25` |
| 7 | `(−1,0),(0,0)` | row 1 / cols −1, 1 | omitted | `D`, `S+D`, `S−D` | none |
| 8 | `(−1,0),(1,0)` | row 0 / cols −1, 1 | kept | `D`, `S+D`, `S−D` | `e ≥ 65` |

**Centre floor.** When the centre `m = e²` is kept, each surviving opposite pair `a², b²` with offset
`o` gives `X² + Y² = e²` with `X > Y > 0`, `o = 2XY`. The offsets are distinct, and `e²` has
`(∏_{p≡1(4)}(2v_p(e)+1) − 1)/2` such representations. So two offsets force `e ≥ 25`, and three force
`e ≥ 65` (the nine-square argument of effective-heights-lean `squares/THEOREM.md` §1, with fewer
offsets).

**Step floor.** Each surviving offset satisfies `o ≥ T(e) = 2(e−1)√(2e−1) ≥ e^{3/2}`, by the same
proof.

The row contents `g_k` are squares; for complete rows they are pairwise coprime, and coprime to the
column contents.

## 3a. Caro–Garcia-Fritz, Theorem 1.2

The source is J. Caro, N. Garcia-Fritz, *Linear x-coordinate relations of triples on elliptic curves*,
arXiv:2310.17592v1. For `E: y² = x³ + Ax² + Bx + C` over `C` and non-zero `c₁, c₂, c₃`, let
`X_{c₁,c₂,c₃} ⊂ E³` be the closure of `{c₁x(P₁) + c₂x(P₂) + c₃x(P₃) = 0}`. Their Theorem 1.2,
verbatim:

> Let `E` be an elliptic curve defined over `C` and let `(c1,c2,c3)` be a triple of non-zero complex
> numbers. Then, the images of all the non-constant morphisms `Φ: E → X_{c1,c2,c3} ⊂ E³` are classified
> into the following cases:
> (a) `{(P, e_E, e_E) : P ∈ E}`, and every coordinate permutation of this elliptic curve.
> (b) `{(P, [u]P, R) : P ∈ E}` with `R ∈ E` and `u` a unit in `End(E)`, satisfying respectively
> `x(R) = −A(c1+c2)/(3c3)` and `c1 + u²c2 = 0`, and every coordinate permutation of this scenario,
> (c) `{(P, [u]P, [v]P) : P ∈ E}` where `u, v` are units in `End(E)` satisfying
> `c1 + c2/u² + c3/v² = 0`, and
> (d) `{([√−2]P, ±P, ±P + (a,0)) : P ∈ E}`, whenever `E: y² = x³ + ax² − 3a²x + a³` for any non-zero
> `a ∈ C^×` and `c1 = 2c2 = 2c3`, and every coordinate permutation of this scenario.
> Here, we identify `End(E)` with a subring of `C`.

**For a full axis** (`(c₁,c₂,c₃) = (1,−2,1)` on `y² = x³ − x`, so `A = 0`, units `±1, ±i`). Every curve
of genus ≤ 1 in an abelian threefold isogenous to `E³` is a translate of an elliptic curve isogenous to
`E`, hence the image of some `Φ: E → E³`. So the theorem classifies **all** curves of geometric genus
≤ 1 on the one-axis surface. Our reading (proved here, by direct substitution):

- (a): boundary;
- (b): only the pair `(1,1)` with `u = ±i`, i.e. `{(P, R, [±i]P)}` with `x(R) = 0`. This is the
  centre-zero CM family. It is the source of the 16 elliptic curves over `m = 0` (Auel–Singer, Prop. 3.3).
- (c): only `u² = v² = 1`, i.e. equal abscissae (`S = 0`);
- (d): never applies, since `(1,−2,1)` is not of the form `c₁ = 2c₂ = 2c₃` up to scaling and
  permutation.

So on a nine-square board no curve of genus ≤ 1 meets the positive distinct chart through a full axis
image. This is a statement about the full-axis surface in `E³` (untwisted marks). Applying it to a curve
of boards needs the untwisted mark map, which exists when the axis class is constant along the curve.
For a varying class the marks live on a double cover of the curve, so one must check separately that
passing to the twist preserves the genus.

**For seven squares.**

- **No full axis.** No seven-square board has a full axis (each omitted cell kills its row and its
  column), so the theorem does not apply to any seven-square configuration.
- **Two-mark axis.** Its two marks satisfy no linear relation: they range over all of `E × E`, and the
  seventh cell enters through the double cover `W` of §1. The cell lies on a column or a diagonal whose
  mark lives on a different twist, so no single-curve three-term relation arises.
- **Low-genus curves on the relevant quotient.** The relevant quotient of `X_7` is `Y_h → Km(E × E)`
  (Proposition 1).
  - Its curves of genus ≤ 1 over which the D-class is constant are exactly the elliptic translates of
    `E × E` along which `h` has only even zeros (Proposition 4.2).
  - Theorem 1.2 does not classify these. Its method (comparing poles of `℘(α_k z + β_k)`) is the
    natural tool to try: see Next.

## 4. Marks as sections; the test on the known board

**4.1 Fields of definition (proved here).** Let `C ⊂ X_7` be an irreducible curve (orbit 1, 2, 7 or 8)
whose plane image is not in `D = 0`, and `K = Q̄(C)`. The two marks are `K`-points of the quadratic twist
of `E` by `δ = [u(u²−1)] ∈ K*/K*²` (Proposition 1). Equivalently, they are morphisms
`φ_k: C̃ → E` from the double cover `C̃ = C(√δ)` with `φ_k ∘ σ = −φ_k`.

- **Fixed twist.** If `δ` is constant, the marks are morphisms `C → E` (up to the constant twist). Their
  halves give `C → E × E`, whose image is a curve: two marks recover the plane point. So a **rational**
  `C` never has a fixed twist, and an elliptic `C` with fixed twist maps onto an elliptic translate in
  `E × E`.
- **Non-fixed twist.** Let `b` be the number of places of `C` where `δ` has odd order. Then `C̃` has genus
  `2g(C) − 1 + b/2`, and the halves `ψ_k` are also anti-invariant (the halving formula is defined over
  `K(√D)`). So `ψ_k` maps the `b` ramification points into `E[2]`, and `φ_k` maps them to `O`.
  - For rational `C` the marks are non-constant only if `b ≥ 4`.
  - If `b = 4`, `C̃` is elliptic, `φ_k` is a homomorphism `C̃ → E`, and `C̃` must be isogenous to
    `y² = x³ − x`: the four places where `δ` is odd have a cross-ratio of CM type `Z[fi]`.
- **Necessary condition for a low-genus lift** (usable test (i)). A plane curve `B` has a component of
  genus ≤ 1 over it on `X_7` only if its preimage in `Km(E×E)` (via `(u,v) ↦ (φ(u),φ(v))`) contains a
  curve `Γ` of genus ≤ 1, and `u(u²−1)·h` has at most `4 − 4g(Γ)` odd places on `Γ`'s normalisation
  (`g(Γ) ≤ 1`), or is a square there.

**4.2 Producing points (usable test (ii); proved here).** If `C` is a curve of genus 1 with fixed twist
`c` and a rational point, then `C` is isogenous over `Q` to `E_c`: a non-constant morphism of genus-1
curves is an isogeny after choosing origins. So `rank C(Q) = rank E_c(Q)`, and **positive rank of `E_c`
gives infinitely many boards on `C`**. The converse scenario of the brief (`C` of rank 0 with a mark map
to a fixed curve of positive rank) cannot occur over `Q`, because isogenous curves have equal rank. For
non-fixed twists the marks are maps from `C̃`, not from `C`.

**Proposition 4.2 (fixed-twist locus; proved here).** Fix a class `n`. The boards of a two-mark-axis
configuration with D-class `n` are exactly the rational points (with `w ≠ 0` and distinct cells) of

    W_n:  w² = n·h(x(2A')/n, x(2B')/n),    (A', B') ∈ E_n(Q) × E_n(Q),

after scaling `D = n` (rows `{0,1}`: `x(2A') = m`, `x(2B') = m + S`). So boards are pairs of points of
`2E_n(Q)` satisfying one square condition. In particular **the fixed-class locus is not a curve in
`E_n × E_n`**: it is the surface `W_n`, a double cover of `E_n × E_n` branched along
`{h(2A',2B') = 0}`. It is of general type: it is birational to a double cover of `X_7` (adjoin `√D`), and
`X_7`, a complete intersection of four quadrics in `P⁶` with nodes, has `K = O(1)` ample, so the
canonical class of the cover, the pullback of `K_{X_7}` plus the ramification, is big.

Its curves of geometric genus ≤ 1 map to curves of genus ≤ 1 in `E × E` (the map is finite), so they lie
over translates `T = (A₀', B₀') + {(aQ', bQ')}`. Over `Q`, a translate through a rational point has
`(a, b) ∈ Z²` coprime: the subgroup is Galois-stable exactly when the slope is rational. The lift over
`T` is `y² = g(2Q')` with `g(Q) = h(x(A₀ + aQ), x(B₀ + bQ))`. Its genus is `1 + 2r`, where `r` is the
number of odd zeros of `g` on `E` (`[2]` is étale); it has genus ≤ 1 iff `r = 0`.

**4.3 The known board (computed).**

- **Lattice data.** `E_154(Q) ≅ Z² ⊕ (Z/2)²` with basis `G1 = (−98, 1176)`, `G2 = (350, 5880)` (Sage),
  regulator 6.910. The Bremner–Sallows marks, scaled to `D = 154`, are exactly `P_0 = 2G1`
  (`x = 7225/36`) and `P_1 = 2G2` (`x = 139129/900`).
- **Lattice search.** In the four configurations with a D-axis pair, every pair `A, B ∈ 2·⟨G1, G2⟩`
  with coefficients `|a_k| ≤ 30` was tested: 15,559,830 tests, exact squareness after a 38-prime
  prefilter. The only board is Bremner–Sallows itself, at coordinates `(1,0), (0,1)`
  ([`twist_search.sage`](twist_search.sage)).
- **Translates through the board** (exact divisors in the function field of `E_154`,
  [`directions.sage`](directions.sage)):

  | Direction `(a,b)` | Odd points `r` | Genus on `X_7` |
  |---|---:|---:|
  | `(1,0)`, `(0,1)` (the lines `m + S = const·D`, `m = const·D`) | 2 | 5 |
  | `(1,±1)` | 4 | 9 |
  | `(1,±2)`, `(2,±1)` | 10 | 21 |

  This is consistent with `r = 2(a²+b²)`. Genus 5 on the lines agrees with a result from the owner's
  earlier squares attack (paused, Dec 2026, previously unpublished; written proof, unrefereed): on every
  line through Bremner's point, keeping all seven squares gives genus ≥ 5.

**Theorem 4.4 (written proof, independently refereed; finite part computed).** No curve of geometric
genus ≤ 1 defined over `Q` passes through the Bremner–Sallows board on its seven-square surface with
constant D-class along the curve, i.e. with the class of `u(u²−1)` in `Q(C)*/Q(C)*²` coming from
`Q*/Q*²`.

*Proof.* By §4.1 and Proposition 4.2, such a curve is a component of the lift over a `Q`-defined
translate `T = (G1, G2) + {(aQ', bQ')}` in `E_c²`, `c` the constant class, with `(a, b)` coprime integers
(`End_Q(E_c) = Z`).

*The class is 154 and the lift is rational (normalisation step, added after the referee's report).*
If `c ≠ 154` modulo squares, the two points of `W_c` over the board are exchanged by Galois. Then the
`Q`-defined `T` contains both, and their difference is `(2G1, 2G2)` up to signs. That gives
`[b](2G1) = [a](2G2)`, contradicting the independence of `G1, G2`. So `c = 154`, and both points over the
board are rational. At either of them the map to `E_154²` is étale, since the seventh cell is non-zero.
So the reduced lift of the smooth translate is smooth there, and the normalisation of the component has
a rational point.

Changing `(G1, G2)` by signs and 2-torsion does not change `g`. The component is an elliptic curve `E'`
with a rational point and an isogeny `ψ: E' → E_154` of degree 1 or 2 onto the `Q'`-coordinate. Since
`ψ(E'(Q)) ⊇ ψψ̂(E(Q)) = 2E(Q)`:

    (*)  h(P_0 + 4aR, P_1 + 4bR) ∈ Q² ∪ {0}   for every R ∈ E_154(Q).

At a prime `p ∤ 2·7·11`, reduction is a homomorphism and preserves squares of `p`-integral values. Let
`Γ_p` be the subgroup of `E_154(F_p)` generated by the reductions of `G1, G2`, and `e_p` its exponent.
Every element of `Γ_p` is the reduction of a rational point. Then (*) implies: for all `R ∈ Γ_p` with
both points finite and `h ≢ 0`, `h(...)` is a square in `F_p`. This depends only on `(a, b) mod e_p`.

At `p = 37`, `Γ_37` has order 18 and exponent 6. (The full image of `E_154(Q)`, with the 2-torsion, is all
of `E_154(F_37)`, of order 36; the test uses `[4]R`, so 2-torsion plays no role.) Exactly the residues
`(a, b) ≡ (0,0), (0,3), (3,0), (3,3) mod 6` pass. Each forces `3 | a` and `3 | b`, which is impossible for
coprime `(a, b)` ([`sieve_directions.sage`](sieve_directions.sage); independent replay in
[`reviews/seven-marks/`](../../reviews/seven-marks/REPORT.md)). ∎

**Scope.** The theorem concerns a constant class only. It does **not** reduce curves of varying class
to translates. Those curves lie over curves of genus ≤ 1 of the Kummer K3 surface through the board's
image (for example fibres of its elliptic fibrations); there a rational curve can lift with higher genus
and low-genus lifts are not excluded. That case is **open** (quotients track). Curves defined only over
`Q(i)` (Gaussian directions) carry finitely many rational points and are not treated.

**Corollary 4.5 (fixed class on any curve).** On any geometrically integral curve over `Q` through
the known board, only finitely many admissible boards have a prescribed D-class `c`. This was
formulated by the referee; the proof is in [`PART2.md`](PART2.md), Corollary 1.6.

**4.5 Other classes (computed).** [`twist_scan.sage`](twist_scan.sage) runs the same lattice search
(box 6 at rank 2, box 3 at rank ≥ 3, PARI `ellrank` points saturated with `ellsaturation`) for every
squarefree `n ≤ 3000` with rank lower bound ≥ 2. **Result:** 149 classes were scanned, and the only
board found is Bremner–Sallows (`n = 154`, coordinates `(1,0), (0,1)`). This is a finite search (about
3.5 minutes): classes whose rank PARI could not certify as ≥ 2 were skipped, and larger coefficients
are not covered. Its point is that the known board sits at the smallest lattice coordinates of its
class, and no other class has a board that small.

## Statements for Lean

All are elementary or finite.

1. **L1:** if `y² − x² = z² − y² = d` in `Z`, then `12 | d`, and `24 | d` if `x` is odd (`decide` on
   `ZMod 8`, `ZMod 3`).
2. **Lemma 3.2:** with `gcd(m,S,D) = 1`, one complete row and one complete column of integer squares
   imply `24 | S`, `24 | D` and `m + iS + jD ≡ 1 [ZMOD 24]` for all `i, j`. Reuse
   `EffectiveHeights/SquaresRankTwo/Board.lean` (same `cell` convention).
3. **Lemma 3.1:** the primitivity reduction (`m, S, D` in the span of the kept cells).
4. The complete-row/column table and the surviving opposite pairs, for the 36 omitted pairs (`decide`).
5. **Proposition 1 identities:**
   - `φ(u) ± 1 = (u² ± 2u − 1)²/(4u(u²−1))` and `φ(u) = (u²+1)²/(4u(u²−1))` (`field_simp; ring`);
   - the known board at `(u,v) = (−7/11, 25/11)`: `u(u²−1)·v(v²−1)` and
     `u(u²−1)(2φ(u) − φ(v) − 1)` are rational squares.
6. **Bremner–Sallows in `E_154`:** `2·(−98, 1176) = (7225/36, ·)` and `2·(350, 5880) = (139129/900, ·)`
   on `y² = x³ − 154²x` (`norm_num` on the tangent formulas).
7. **Dyadic unit fact:** for an odd integer `u`, `min(v₂(u−1), v₂(u+1)) = 1`. Archimedean identity:
   `B² − C² = (X_i − X_j)²(X_iX_j + 1)²` when `Y_k² = X_k³ − X_k`.
8. **The `p = 37` certificate:** the 18-element group `Γ_37`, generated by the reductions of `G1`, `G2`.
   Only the residues `(a,b) ≡ (0,0), (0,3), (3,0), (3,3) mod 6` pass. The referee's shorter version uses
   two points `R = (2,11), (2,26)` and residues mod 3. A finite computation over `F_37`, checkable by
   `decide`; Proposition 4.2 and (*) enter as named hypotheses.

## Next

1. **Low-genus curves through the known board with varying D-class.** These are elliptic and rational
   curves of `Km(E_i × E_i)` through its image, e.g. the fibres of its elliptic fibrations. Test their
   contact with the branch curve `u(u²−1)h = 0`. This is the remaining case of Theorem 4.4 and the
   natural task for the quotients track.
2. **Classify the translates with `r = 0`** (genus-1 fixed-twist curves on the two-mark-axis surfaces),
   over all base points, by the pole comparison of Caro–Garcia-Fritz applied to
   `h(℘(αz+β₁), ℘(α'z+β₂))`. Any such translate with a rational point and a rank-positive class gives
   infinitely many seven-square boards.
3. **Arithmetic on the region `R` of (D):** row contents `g_k ≳ √M`. Test whether large square
   contents dividing both `D` and a row middle are compatible with the complete column (local sieve);
   this could close independence.
4. A proof that the two-mark relation curves have genus ≥ 2 for all `(α, β)`, not only `α² + β² ≤ 13`.
5. The analogous model for orbits 3–6 (one mark per axis, two different twists).

## Reproduction

From `seven/marks/`. Wrapper paths are those of the project tool setup; every job of more than a few
seconds was run under the shared limiter.

~~~sh
nice -n 19 python3 -B parity_lemmas.py                 # Lemmas 3.1-3.2, table of §3 (3 s)
nice -n 19 ../../.venv/bin/python -B pair_gram.py      # Theorem 2.1 check on the known board (1 s)
sage twist_search.sage 154 30                           # §4.3 lattice search (13 min)
sage directions.sage bremner 5                          # §4.3 genus table (a few s of CPU)
sage sieve_directions.sage 60                           # Theorem 4.4, stops at p = 37 (seconds of CPU)
sage relation_curves.sage 13                            # §2 relation curves (seconds)
sage twist_scan.sage 3000 6                             # §4.5
~~~

`directions.sage origin N` gives the genus of the σ-invariant relation curves on `W` (before the quotient
by `σ`), for comparison: 17, 33, 49 for `{1,2}, {1,3}, {2,3}`.
