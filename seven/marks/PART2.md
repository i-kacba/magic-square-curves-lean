# Seven-square marks, part 2: constant classes and local filters

**Outcome.**

1. **Fixed-class covers classified (Theorem 1.4, restated after the referee).** On the four seven-square
   surfaces with two complete parallel lines (`7a`, `7b`, `7d`, `7g`) I classified, over `Q̄` and with no
   base point, the curves of genus ≤ 1 on the fixed-class covers `W_c`. Their non-degenerate plane images
   are 17 curves over `Q` (reproduced independently by the referee). On `X_A`, 15 of them have constant
   two-row class; the `7d` line `2m + S = 0` and the quartic `Γ` have varying class.
   - None is new.
   - Every one fails the 2-adic filter, so none carries a rational board.
   - This is **not** a classification of varying-class curves on `X_A`: the referee found the omitted
     `7b` line `2m + S = 0` and the conjugate conics `2m(m+S) ± i((m+S)² − D²) = 0` (§1.4).
   - **Corollary 1.6.** On these four surfaces **every curve carries only finitely many boards of any
     single class of that step**. Infinitely many boards on a curve must spread over infinitely many
     D-classes.
   - This proves the referee's open statement for the known board (`REPORT.md`, Corollary 4.5).
   - With one constant class only: a rational lift is a line through the triple point of that line
     (45 of 45 census cases agree). A genus-1 lift with a **non-constant** half-mark has
     `j ∈ {1728, 66³}` and the rank of the twist `E_c`. With a constant half-mark it lies over a line, and
     non-CM `j` occur (corrected after the referee).
2. **Local filter (Theorem L).** At `p = 2` and `p = 3` a point `(m:S:D)` lifts to any seven-square (or
   eight-square) surface iff `S/m, D/m ∈ 8Z₂` (resp. `∈ 3Z₃`), and then it lifts to the nine-square
   surface too. Locally at 2 and 3, seven squares are nine squares. The filters are **necessary**
   conditions. Proved direction: a board gives a point in the ball, and a smooth point of the curve in
   the ball gives trivial classes (Proposition L3). Trivial classes alone do not give a ball point.
   - **Filter** (singular points included). A primitive integral curve `F(m,S,D) = 0` carries a non-degenerate seven-square board
     only if `F(1, 8s, 8d) = 0` is solvable in `Z₂` and `F(1, 3s, 3d) = 0` in `Z₃`. In particular
     `24 | [m^deg F]F`, i.e. the curve passes through `(1:0:0)` modulo 24.
   - **On the census.** All 74 non-degenerate curves over `Q` of the low-degree census for `k ≥ 7` fail
     at 2. The 25 that pass both tests are degenerate lines through `(1:0:0)`.
   - **Why the obstruction group is `⟨−1, 2, 3⟩`.** `⟨−1, 2, 3⟩` maps isomorphically onto
     `Q₂*/Q₂*²`, so every non-trivial obstruction constant from the search tracks is a 2-adic
     obstruction. A constant ratio of two cells, kept or released, must have square-free part
     `≡ 1 mod 24`.
3. Task 3 (local sieve on the large-content region) was not started.

Labels: **proved here** (written proof, unrefereed), **computed** (exact computer algebra), **open**.

## 0. Dictionary

| `REPORT.md` orbit | Released cells (my representative) | Canonical name |
|---:|---|---|
| 1 | `(−1,−1), (−1,0)` | `7b` (Bremner–Sallows) |
| 2 | `(−1,−1), (−1,1)` | `7d` |
| 3 | `(−1,−1), (0,0)` | `7h` |
| 4 | `(−1,−1), (0,1)` | `7e` |
| 5 | `(−1,−1), (1,1)` | `7f` (hourglass) |
| 6 | `(−1,0), (0,−1)` | `7c` |
| 7 | `(−1,0), (0,0)` | `7g` |
| 8 | `(−1,0), (1,0)` | `7a` |

The two-row configurations of `REPORT.md` §1 are `7b`, `7d` (rows `{0,1}`) and `7a`, `7g` (two complete
columns; after `S ↔ D` they become rows `{−1,1}`). In §1 the formulas for `7a`, `7g` are written in
those swapped coordinates.

## 1. Curves with a constant class

**Definitions.** A *complete line* `L` of a configuration `A` is a row, column or diagonal of three
kept cells. Its step `δ_L ∈ {D, S, S+D, S−D}` and middle `M_L` give the mark `P_L = (M_L, ∏ roots)` on
`E_{δ_L}`, the double of a rational point (Robertson's halving). For an irreducible curve `C` on `X_A`
and a kept cell `c₀`, the *class of `L` along `C`* is `[δ_L/c₀] ∈ K(C)*/K(C)*²`. It does not depend on
`c₀`, because ratios of kept cells are squares on `X_A`. It is *constant* if it comes from `K*`
(`K = Q`, or `Q̄` for geometric statements). Write `E: y² = x³ − x`, `X_L = M_L/δ_L`, and `F(u) = u(u²−1)`.

**Lemma 1.1 (proved here).** If the class of `L` is constant, equal to `c`, along `C`, then the half of
`P_L` is a morphism `ψ_L: C̃ → E_c` from the normalisation, and `x(2ψ_L) = c·X_L`. If two different
complete lines `L₁, L₂` have constant classes, `(ψ₁, ψ₂): C̃ → E_{c₁} × E_{c₂}` has a curve as image:
the pencils `M_{L_k} − X δ_{L_k}` have different centres (the triple points of the two lines), so
`(X₁, X₂)` determines the plane point.

*Proof.* The half `(U, V)` of a complete line with roots `a, b, c` is `U = (a+b)(b+c)`,
`V = U(a+c)`, a point of `E_{δ}` over `K(C)`. Rescaling by `√(δ/c)` (a function on `C`, by the
constancy) gives a `K(C)`-point of `E_c`, i.e. a morphism from the normalisation. ∎

**Proposition 1.2 (one constant class; proved here).** Let `C ⊂ X_A` be non-degenerate (no cell
identically zero, no two cells identically equal), of geometric genus ≤ 1, with the class of a complete
line `L` constant.

- (a) If `C` is rational, its plane image is a line through the triple point of `L`.
- (b) If `C` has genus 1 **and the half-mark `ψ_L: C̃ → E_c` is non-constant**, then `C` is isogenous over
  `Q̄` to `E`. If moreover `C` is defined over `Q` with a rational point, it is `Q`-isogenous to `E_c`, so
  `j(C) ∈ {1728, 287496 = 66³}` and `rank C(Q) = rank E_c(Q)`.
- (c) If `C` has genus 1 and `ψ_L` is constant, its plane image is a line through the triple point of `L`
  (as in (a)), and `C` need not be CM. **Corrected after the referee**, whose counterexample is the `7a`
  line `3m − S − D = 0` with constant diagonal class `(S+D)/m = 3`: branch points
  `m = −1, 0, 1/2, 1` in the chart `D = 1`, so `j = 21952/9`. Over the seven-cell configurations the
  constant-mark genus-1 lines give `j = 1728, 438976/225, 21952/9, 35152/9, 148176/25`.

*Proof.* (a) A rational curve maps constantly to `E_c`, so `X_L` is constant on `C`, and the plane
image lies in `M_L = X_L δ_L`, a line through the triple point `M_L = δ_L = 0`. The same holds in (c).

(b) A non-constant `ψ_L` is an isogeny after a choice of origin. The `Q`-isogeny class of the
congruent-number curve `E_c` consists of curves with `j = 1728` or `66³`. The first version stated (b)
without the hypothesis on `ψ_L`; that is false. ∎

*Check (computed, [`census_classes.py`](census_classes.py)).* For the 45 pairs (census curve over `Q`
with a rational lift, complete line) the constant-class test agrees with (a) in all 45 cases.

**Proposition 1.3 (two constant classes; proved here).** If `C` (non-degenerate, genus ≤ 1) has
constant classes for two different complete lines, then `C` has genus 1. Its image in `E × E` (over
`Q̄`, where all `E_c` are isomorphic) is a translate `T` of an elliptic subgroup `{(αQ, βQ)}`, with
`α, β ∈ Z[i]` coprime; `C → T` has degree 1 or 2. Every remaining kept cell `c`, written as a function on
`T`, has only zeros and poles of even order.

*Proof.* An abelian surface contains no rational curves, and a curve of geometric genus 1 in it is a
translate of an elliptic subgroup. Over `T` the kept cells outside `L₁ ∪ L₂` are square-root covers. A
lift of genus ≤ 1 of the elliptic curve `T` is unramified, so all their valuations are even. ∎

### 1.4 The two-row configurations: complete list

For `7b`, `7d` (rows `{0,1}`) and `7a`, `7g` (rows `{−1,1}` after `S ↔ D`), the two marks lie on the same
twist. By `REPORT.md`, Proposition 1 (refereed), in mark coordinates `(A, B) ∈ E × E` the seventh cell
divided by `D` is `h = c₁x(A) + c₂x(B) + c₃`:

| Name | Complete rows | Seventh cell | `(c₁, c₂, c₃)` | Nodes `N` of `Z = {h = 0}` |
|---|---|---|---|---:|
| `7b` | `{0,1}` | `(−1,−1)` | `(2, −1, −1)` | 3 |
| `7d` | `{0,1}` | `(−1,0)` | `(2, −1, 0)` | 2 |
| `7a` | `{−1,1}` | `(0,0)` | `(½, ½, 0)` | 4 (`Z` = two Gaussian elliptic subgroups) |
| `7g` | `{−1,1}` | `(0,1)` | `(½, ½, 1)` | 2 |

**Lemma 1.5 (Gauss bound; proved here).** `Z ⊂ E × E` is the preimage of the curve
`c₁X + c₂Y + c₃ = 0` of bidegree `(1,1)` in `P¹ × P¹` under `(x, x)`, so `Z ≡ 2F₁ + 2F₂` with
`F₁ = {O} × E`, `F₂ = E × {O}`, `Z² = 8`, `p_a(Z) = 5`. Its singularities are ordinary nodes, one over
each point of `{0, ±1, ∞}²` on the curve (always including `(∞,∞)`).

If a translate `T = p + {(αQ, βQ)}`, not contained in `Z`, meets `Z` with every local intersection number
even, then

- `T·Z = 2(|α|² + |β|²) ≤ 16 − 2N`, so `|α|² + |β|² ≤ 8 − N ≤ 6`;
- `T` passes through a node of `Z`, or through a smooth point of `Z` where `Z` is tangent to the direction
  `(α : β)`.

*Proof.* `T·F₁ = deg α = |α|²`, so `T·Z = 2(|α|² + |β|²)`.

- **The invariant form.** Let `ω = β dz₁ − α dz₂`, the invariant form that vanishes along `T`. Its
  pullback to the normalisation `Z̃_k` of each component is zero only if `Z_k` is parallel to `T` (then
  `T ∩ Z_k = ∅`). Otherwise it has `2g(Z̃_k) − 2` zeros. Summed over the components, and with
  `Σ_k (2g(Z̃_k) − 2) = 2p_a(Z) − 2 − 2N = 8 − 2N`, there are at most `8 − 2N` zeros. Each component has
  genus ≥ 1, since an abelian surface has no rational curves.
- **Tangency.** A branch of `Z` with contact `i` with `T` contributes `i − 1` zeros.
- **Smooth points.** At a smooth point the local intersection is even, so `i ≥ 2` and `i ≤ 2(i − 1)`.
- **Nodes.** A node on `T` contributes `2 + Σ_branches (i − 1)`.

Hence `T·Z ≤ 2(8 − 2N) + 2N`. The second claim holds because `T·Z > 0`. ∎

The evenness of every local intersection is exactly the condition that the seventh-cell function `g`
on `T` has only even zeros, i.e. that the lift over `T` has genus 1. With `r` odd places of `g` on `T`
the lift has genus `1 + 2r` (`REPORT.md` §4, refereed). The tangency points solve `h = 0` together with
`c₁α y(A) + c₂β y(B) = 0` (`dx/dz = 2y`). This is a cubic in `x(A)`, and it vanishes identically only for
`7a` with `α = ±iβ`, where the components of `Z` are parallel to `T`.

**Theorem 1.4 (proved here; finite part computed; restated after the referee's report).** Let
`A ∈ {7a, 7b, 7d, 7g}` and `c ∈ Q̄*`. Let `W_c` be the cover of `X_A` obtained by adjoining `√(δ/(c·c₀))`
(`δ` the two-row step, `c₀` a kept cell), i.e. the fixed-class cover. Every curve of geometric genus ≤ 1
on `W_c` dominating a non-degenerate plane curve lies over one of the **17 plane images** in the table.
(The referee reproduced the 17 independently.) Each is the image of a translate of `E × E` meeting `Z`
with even intersection numbers everywhere.

**Consequence on `X_A`.** A non-degenerate curve of genus ≤ 1 on `X_A` along which the two-row class is
constant lifts to some `W_c` with the same genus, so it lies over one of the 17 images. Exactly **15** of
them really have constant two-row class on `X_A`. The `7d` line `2m + S = 0` and the `7d` quartic
`Γ` have rational lifts on `X_7d` with varying class: their base curves have relative rank 2 and three
branch places, so their lifts are rational and the class varies.

**Scope.** This is **not** a classification of curves of genus ≤ 1 with varying class on `X_A`. A
translate whose lift to `W_c` is ramified can still give a curve of genus ≤ 1 on `X_A`, and such curves
are missed. Examples on `7b`, found by the referee:

- the line `2m + S = 0`, from the subgroup `(P, [i]P)`, genus-1 lifts, only the column-1 class constant
  ([`xa_status.py`](xa_status.py), computed);
- the conjugate conics `2X_A X_B ± i(X_B² − 1) = 0`, i.e. `A = [1 ± i]B` (using
  `x([1+i]P) = −i(x² − 1)/(2x)`). In the plane:

      2m(m + S) ± i((m + S)² − D²) = 0,

  over `Q(i)`, with genus-1 lifts on `X_7b` and genus-3 lifts for the companion relations `B = [1 ± i]A`
  ([`gaussian_conics.sage`](gaussian_conics.sage)). Rational points lie on both conjugates, where
  `m(m+S) = 0` and `(m+S)² = D²`, i.e. on degenerate lines, so they carry no rational board.

**Coordinates.** The table is in the canonical coordinates of `surfaces/invariants/NAMES.md`. For `7a`
and `7g` the computation ran in the swapped frame, and for `7b` in Bremner's orientation (seventh cell
`(−1,−1)`); all equations were transformed back. The 7b entries of the first version of this table
were in Bremner's orientation and have been corrected by `D ↦ −D`.

| Name | Plane image over `Q` | Class of the two-row step on `X_A` | `F(1,0,0)` |
|---|---|---|---:|
| `7b` | `2m + D = 0` | constant, genus-1 lifts | 2 |
| `7b` | `m + S − 3D = 0` | constant, genus-1 lifts | 1 |
| `7b` | `m² + mS − SD + D² = 0` (Gaussian directions `(1, ±i)`) | constant, genus-1 lifts | 1 |
| `7d` | `2m − D = 0`, `2m + D = 0` | constant, genus-1 lifts | ∓2 |
| `7d` | `m + S − 2D = 0`, `m + S + 2D = 0` | constant, genus-1 lifts | 1 |
| `7d` | `2m + S = 0` | **varying**: rational lifts on `X_7d` | 2 |
| `7d` | `5m⁴ + 4m³S − 2m²D² − 4mSD² + D⁴ = 0` (`Γ`) | **varying**: rational lifts | 5 |
| `7d` | `m(m+S)⁴ − 2D²(m³ + 4m²S + 5mS² + 2S³) + D⁴(5m + 4S) = 0` (directions `(2, ±i)`) | constant | 1 |
| `7a` | `m² + S² − D² = 0` | constant, genus-1 lifts | 1 |
| `7g` | `m + 2S ± D = 0`, `m + 3S ± D = 0` | constant, genus-1 lifts | 1 |
| `7g` | `m² − S² − D² = 0` (directions `(1, ±i)`) | constant, genus-1 lifts | 1 |
| `7g` | `Φ`: `m⁴ − 2m²D² + D⁴ − 8m³S + 8mD²S + 2m²S² + 14D²S² + 8mS³ + S⁴ = 0` (directions `(1, ±1)`) | constant | 1 |

Degenerate translates (a coordinate fixed at 2-torsion, `A = ±B`, a cell line, `S = 0`, `m = 0`) are in
the logs [`out/`](out/).

**None of these curves carries a rational board.** For every image `F(1,0,0) ≢ 0 mod 8` (Corollary L1).

**Known curves.**

- `Γ` is the quotients track's quartic with rational lifts over `Q(i)` (after `S ↦ −S`).
- The `7d` quintic is its `(φ₀, φ₁) = (2, i)` curve (`surfaces/quotients/`).
- The `7g` quartic is `Φ` of `search/low-degree/REPORT.md` (identical after `S ↦ −S`).
- The conics are census conics, and the lines are in the refereed line theorem.

None of the 17 is new.

*Proof.* By Proposition 1.3 such a curve lies over a translate `T` with even intersections. Lemma 1.5
bounds the direction by `|α|² + |β|² ≤ 6` and forces `T` through a node or a tangency point.
[`classify_translates.sage`](classify_translates.sage) enumerates every direction with
`|α|² + |β|² ≤ 8`, up to units and conjugation of the ratio, together with all nodes and all tangency
points (exact, in number fields containing `i`). For each candidate it decides whether all intersection
numbers are even:

- **odd** is certified by an odd multiplicity of the reduced function modulo a split prime: reduction can
  merge zeros, but a zero of even order never becomes odd;
- **even** is decided exactly, from the divisor of `g` in the function field of `E` over the field of the
  point.

**What the computation leaves.** The translates with a coordinate fixed at 2-torsion, or with
`A = ±B`, are degenerate (a zero cell, `D = 0` or `S = 0`). The rest is the table.

The logs' tags "relation curve" / "class constant" record only which candidate point generated a
translate, not the class on `X_A`. As the referee notes, `T = p + H` is stable under negation iff
`2p ∈ H`. The class on `X_A` was therefore determined separately (table above;
[`xa_status.py`](xa_status.py)). The computation took 4 to 8 minutes per configuration on the remote
machine. ∎

**Fields of definition.** Every plane image is defined over `Q`. The translates are defined over `Q(i)`
together with the field of their base point; the logs give the defining polynomials, of degree up to
8. For example, the `7b` line `m + S + 3D = 0` comes from `B = (−3, √−24)`, and the Gaussian
directions come in conjugate pairs with the same plane image. Over `Q` the components of the lifts are
defined over `Q(√κ)` with non-trivial `κ ∈ ⟨−1, 2, 3⟩`, in agreement with Theorem F of
`exotic/second/REPORT.md`.

**Corollary 1.6 (finitely many boards per class; proved here).** For `A ∈ {7a, 7b, 7d, 7g}` and any
geometrically integral plane curve `B` over `Q`, only finitely many rational boards of configuration `A`
on `B` have a given class `c` of the two-row step.

*Proof (the argument the referee sketched for the known board, made general).*

1. Boards of class `c` are rational points of `W_c` (`REPORT.md`, Proposition 4.2). Infinitely many
   would give a geometrically integral component of the preimage of `B` in `W_c` with infinitely many
   rational points.
2. By Faltings that component has geometric genus ≤ 1. Since `W_c → E_c²` is finite, it maps onto a
   translate `T` with even intersections (Proposition 1.3 applied on `W_c`).
3. By Theorem 1.4 and its proof, `B` is degenerate or one of the curves of the table (constant-class or
   relation curve). Every curve in the table fails the 2-adic filter of Theorem L, so it carries no
   rational board at all. ∎

In particular, on any curve through the Bremner–Sallows board only finitely many boards have
D-class 154, or any other fixed class (`REPORT.md`, Corollary 4.5, formulated by the referee). The
statement leaves open infinitely many boards spread over infinitely many classes.

### 1.7 Comparison with the low-degree census

[`census_classes.py`](census_classes.py) tests, for every census curve over `Q` (seven cells) and every
complete line of its configuration, whether the line's class is constant on the lift.

- **Rational lifts.** A class is constant exactly on the lines through the triple point of that line
  (45 of 45 agree with Proposition 1.2(a)). Examples: `2m = S` with column 0 (configuration
  `XXX/XX./X.X`), and `3m = S + D` with the diagonal `S + D`.
- **Genus-1 lifts.** 58 (curve, line) pairs have a constant class. Of the conics:
  - `m² − mS − SD + D² = 0` for `7b` (rows −1, 0 in the census frame): two-row class constant. It is the
    conic of Theorem 1.4 for `7b` (after `S ↦ −S`).
  - `m² − S² + D² = 0` for `7a` (rows ±1 in the census frame): it is the `7a` conic of Theorem 1.4. It
    also has both diagonal classes constant.
  - `m² = S² + D²`:
    - in `7g` (census mask `.XX/X.X/XXX`) both complete columns have constant class, so it falls under
      Theorem 1.4 for `7g`;
    - in `7h` (`XXX/X.X/X.X`) a row and a column have constant class, which Proposition 1.3 covers but
      Theorem 1.4 does not.
  - `9m² + 16D² − 8DS − 8S² = 0` in `7a`: only the diagonal `S−D` is constant, a single class
    (Proposition 1.2(b)).

All of them carry a non-square constant ratio, hence no rational board. Every census curve with a
constant two-row class is in the table of Theorem 1.4, an independent check of its completeness in low
degree.

### 1.8 Other pairs of lines (open)

Proposition 1.3 reduces any two constant classes to translates with even intersections against the
zero curves of the remaining kept cells (two cells when the lines meet, one when they are parallel).
For a row and a column, or two diagonals, the remaining cells are ratios of bilinear forms in
`(X₁, X₂)`. Lemma 1.5 applies to each zero curve separately, so the same enumeration decides those
cases: `7c`, `7e`, `7f`, `7h`, and mixed pairs in `7a`, `7b`. This was not run; it is the next
computation. A theorem saying that *every* class must vary along a curve carrying infinitely many boards
is out of reach by this method. A single constant class gives only Proposition 1.2(b) (with a non-constant half-mark), and genus-1
curves of rank > 0 with one constant class are not excluded.

## 2. Local facts as a filter

**Theorem L (proved here).** Let `p ∈ {2, 3}` and `A` any configuration containing a complete row and a
complete column (all seven- and eight-square ones). For `(m:S:D) ∈ P²(Q_p)` the following are equivalent:

- (i) the point lifts to `X_A(Q_p)` with non-zero kept cells;
- (ii) it lifts to the nine-square surface `X_9(Q_p)` with all cells non-zero;
- (iii) `m ≠ 0` and `S/m, D/m ∈ 8Z₂` (`p = 2`), resp. `∈ 3Z₃` (`p = 3`).

*Proof.* (iii)⇒(ii): every cell is `m(1 + is/m + jd/m)`, and the bracket is `≡ 1 mod 8`
(resp. `mod 3`), hence a square in `Z_p`. (ii)⇒(i) is trivial. (i)⇒(iii) is `REPORT.md`, Lemma 3.2
(refereed) read in `Z_p` for a `p`-adically primitive representative (`gcd(m,S,D)` a unit; Lemma 3.1
works in `Z_p`):

- Squares in `Z_p` have residues in `{0, 1, 4}` mod 8 (resp. `{0, 1}` mod 3).
- So a complete line has step `≡ 0 mod 4` and `mod 3`, and its entries are congruent mod 4.
- A complete row and column share a cell. If their entries were all even (resp. all divisible by 3),
  so would be `m, S, D`.
- Hence the entries are units, the steps are `≡ 0 mod 8` (`mod 3`), and `m` is a unit. ∎

So every primitive rational board satisfies `24 | S`, `24 | D` and `m ≡ 1 mod 24`, and its two released
cells are 2-adic and 3-adic squares as well. No local condition at 2 or 3 distinguishes seven squares
from nine. At the real place the statement needs all nine entries positive: the referee's example
`(8:6:5)` is a real board for `7b` with distinct entries and positive kept cells, but the released entry
`m − S − D = −3` (corrected after the referee). At primes `p ≥ 5` there is no such statement.

**Corollary L1 (filter for curves).** If a plane curve `B` over `Q` carries a non-degenerate rational
board of any seven- or eight-square configuration, then:

- `B(Q₂)` meets `U₂ = {|S/m|₂, |D/m|₂ ≤ 1/8}` and `B(Q₃)` meets `U₃ = {|S/m|₃, |D/m|₃ ≤ 1/3}`;
- for a primitive integral equation `F`: `F(1, 8s, 8d)` has a zero in `Z₂²` and `F(1, 3s, 3d)` one in
  `Z₃²`, so `24 | F(1, 0, 0)`;
- any constant ratio `κ` of two cells along `B` (kept or released) has square-free part `≡ 1 mod 24`;
  `κ > 0` if both cells are kept.

For a rational parametrisation the sets of good parameters in `P¹(Q₂)`, `P¹(Q₃)` are open and closed and
computable. Caveats (from the referee):

- the parametrisation test sees only points with a rational parameter, so it can miss a singular plane
  point with no rational point above it on the normalisation (the referee's cubic
  `m(U² − 2V²) − V³ = 0` through the known board is an example); for arbitrary curves use the equation
  test above;
- the script raises an error at its fixed refinement depth, which signals a base point of the
  parametrisation. [`local_filter.py`](local_filter.py) decides them exactly by ball refinement, since `U_p` is
defined by congruences on a primitive representative.

**On the census (computed).** Of the 103 curves over `Q` of `search/low-degree/census.json` with
`k ≥ 7`:

- 78 fail at 2, and 68 of those also fail at 3;
- none fails at 3 alone;
- the 25 that pass both are the degenerate lines `D = 0` and `S = D` (through `(1:0:0)`);
- no non-degenerate curve with a non-square relation constant passes.

The 2-adic test alone therefore reproduces every obstruction of `SQUARE-CLASSES.md` over `Q`.

**Why `⟨−1, 2, 3⟩` (answer to the search-lowdeg observation).**
`Q₂*/Q₂*² = {±1, ±2, ±5, ±10}` and `3 ≡ −5` modulo `Q₂*²` (`−15 ≡ 1 mod 8`). So `⟨−1, 2, 3⟩` maps
isomorphically onto `Q₂*/Q₂*²`, and each non-trivial element is a 2-adic non-square. By Theorem L any
constant cell ratio along a curve carrying boards is a 2-adic square. Hence every obstruction constant
in `⟨−1, 2, 3⟩` is an instance of Theorem L at 2. That the constants found so far lie in `⟨−1, 2, 3⟩` at
all is a statement about the arrangement (the grid coordinates are 0, ±1, ±2); it belongs to the
geometric side (search-lowdeg).

Constants with square-free part `≡ 1 mod 24`, for example 73, 97, 145, would be invisible to every local
test at 2, 3 and ∞, and would need a global argument. A constant `≢ 1 mod 24` with an odd part
`≡ 1 mod 8` (for example 17, −7) is obstructed at 3.

**Proposition L3 (why κ is never trivial: a 2-adic reformulation; proved here, uses Theorem F of
`exotic/second/REPORT.md`, unrefereed).** Let `B` be a geometrically integral plane curve over `Q`, and
suppose its lift to `X_A` (`A` a seven-square configuration) has negative components of genus ≤ 1. By
Theorem F they are defined over `Q(√κ_n)` with all `κ_n ∈ ⟨−1, 2, 3⟩`.

- (a) The components are defined over `Q` iff they are defined over `Q₂`. Proof: `⟨−1, 2, 3⟩` injects
  into `Q₂*/Q₂*²`.
- (b) If `B(Q₂)` contains a smooth point in `U₂` off the cell lines, then every component is defined over
  `Q₂`, hence over `Q`, so κ is trivial.
  *Proof.* At such a point every cell is a non-zero 2-adic square (Theorem L), so all `2⁶` points of the
  lift above it are `Q₂`-rational. The lift is étale there, so each point lies on exactly one component,
  which Galois over `Q₂` must fix.
- (c) A `Q₂`-point of a component off the branch locus lies over `B(Q₂) ∩ U₂` (Theorem L). This
  presupposes such a point; trivial κ alone does not provide one.

**Proved direction only (corrected after the referee):**

- a rational board on `B` gives a point of `B(Q₂) ∩ U₂` (Theorem L);
- a smooth point of `B(Q₂) ∩ U₂` gives trivial classes ((b) with Theorem F).

The converse, trivial classes ⇒ a ball point, is **not** proved, and the earlier sentence calling "κ
trivial" a purely 2-adic condition is withdrawn.

- The real place cannot see the classes `2, 3, 6`, and the place 3 cannot see `−2`. Only 2 sees the
  whole group.
- `(1:0:0)` is the point where all cells are equal: the common point of the eight coincidence lines
  `S = 0, D = 0, S = ±D, S = ±2D, 2S = ±D`, and on none of the cell lines.

In particular a curve that carries boards must come 2-adically close to the all-equal point `(1:0:0)`.
Every non-degenerate curve of genus ≤ 1 found so far stays away from it:

- the 74 non-degenerate census curves;
- the quotients track's quartic `D⁴ + 4D²Sm − 2D²m² − 4Sm³ + 5m⁴ = 0` (`F(1,0,0) = 5`, odd);
- the hourglass conics `3m² = 4(S² ± SD + D²)` (`F(1,0,0) = 3`).

Lines through `(1:0:0)` show the pattern: a line `S = λD` has lift genus ≤ 1 only when two cells
coincide on it, i.e. only for the degenerate `λ`. I have no proof for general curves. A trivial-κ curve,
if one exists, must pass through (or 2-adically very near) `(1:0:0)`, which makes curves through that
point the targeted next census (open).

### Comparison with the other tracks

- **search-lowdeg, `search/low-degree/PART2.md` (unrefereed).**
  - Its Proposition L (every non-trivial class of `⟨−1, 2, 3⟩` is a 2-adic non-square, so every known
    obstruction is 2-adic) is the statement I reached independently above; cite theirs for it.
  - What Theorem L adds is the exact 2-adic and 3-adic image: the balls `U₂`, `U₃` around `(1:0:0)`. It
    gives the test `24 | F(1,0,0)` without computing any relation constant, and shows that locally at 2
    and 3 a seven-square point is a nine-square point.
  - Their Theorem P (trivial forced classes only when every crossing odd place lies on `S = 0`, `D = 0`
    or `S = ±D`) and Proposition L3 point the same way: these four lines all pass through `(1:0:0)`,
    the centre of `U₂` and `U₃`.
- **campedelli, `seven/campedelli/REPORT.md`.** The congruences of Lemma 3.2 / Theorem L (`24 | S`,
  `24 | D`, all entries `≡ 1 mod 24` on a primitive board) are precisely the local description at 2 and
  3 of the **trivial twist** `x_c² = l_c` among its 274 locally soluble twists `d_c x_c² = l_c`.
  - At 2 and 3 the trivial twist's points are exactly the primitive points with `S/m, D/m ∈ 24·Z_(2,3)`.
  - Every other twist `d` with all `d_c ≡ 1 mod 24` up to squares has the same local image at 2 and 3.
  - That the trivial twist has the largest local volume (their Monte Carlo) agrees with `U₂ × U₃` being
    a full ball. Local volume alone does not explain why the known curves avoid it (their conclusion,
    and Proposition L3 here).

## 3. Task 3

Not started (the local sieve on the large-content region of `REPORT.md`, (D)).

## For the quotients track

- **Branch curve of `7b` on `Km(E × E)`.** The low-genus curves of varying class through the known board
  lie over curves Γ of genus ≤ 1 on `Km(E × E)` meeting the branch curve `F(u)·h(φ(u), φ(v)) = 0` evenly.
  For `7b` that is the image of `Z` (Lemma 1.5): bidegree `(1,1)` in `(φ(u), φ(v))`, nodal with 3 nodes
  over `(0,−1)`, `(1,1)`, `(∞,∞)` of `P¹ × P¹`, and the branch lines `F(u) = 0`. The Gauss-map count of
  Lemma 1.5 bounds the elliptic translates; for a non-translate Γ the analogous bound is
  `Γ·Z ≤ 2(2g(Z̃) − 2 + …)` with the canonical-class term of the K3 instead of 0.
- **Fixed-class translates are finished.** Any curve of genus ≤ 1 found through the board must have
  varying class (Corollary 1.6). Its points then lie in infinitely many D-classes.
- **Local filter.** Theorem L gives a necessary test for every candidate curve: solubility of
  `F(1, 8s, 8d) = 0` in `Z₂` and of `F(1, 3s, 3d) = 0` in `Z₃`. Singular points count; no smoothness is
  required. The coefficient congruence `24 | F(1,0,0)` is the constant-time part.

## Statements for Lean

1. **Theorem L, finite core:** for `m, S, D ∈ ZMod 8` with `m` odd, `S ≡ D ≡ 0` implies every
   `m + iS + jD ≡ 1 [8]` after multiplying by `m⁻¹`. Conversely, a complete row and column of squares
   mod 8 with not all entries even forces `S ≡ D ≡ 0 mod 8`. The same mod 3. `decide`.
2. **`24 | F(1,0,0)`:** for integral `F` and integers `s, d`, `F(1, 24s, 24d) ≡ F(1,0,0) mod 24`.
3. `⟨−1, 2, 3⟩ → Q₂*/Q₂*²` is a bijection: the 8 products `±2^a 3^b` (`a, b ∈ {0,1}`) have pairwise
   distinct classes, checked on `±2^a·(unit mod 8)`.
4. **Lemma 1.5, numerical part:** `Z² = 8`, `p_a = 5`, the node counts of the table (`decide` over
   `{0, ±1}²`).
5. **Proposition 1.2(b), isogeny class:** `j(y² = x³ − c²x) = 1728`, and the 2-isogenous curves have
   `j = 1728` or `66³` (polynomial identities).

## Next

1. **The 2-adic geometry of the trivial twist near the four lines `S = 0`, `D = 0`, `S = ±D`** (the
   orchestrator's question).
   - By Theorem L the trivial twist's 2-adic points are the ball `U₂` around `(1:0:0)`, and the four lines
     pass through its centre.
   - Next computation: for curves with three or four free odd places, compute the 2-adic distance of the
     curve to `(1:0:0)` as a function of its contact data with the four lines.
   - The test that decides is `F(1, 8s, 8d) = 0` in `Z₂`, and `24 | F(1,0,0)` is a necessary condition
     for it.
2. Run the enumeration of §1.8 for a row and a column (`7c`, `7e`, `7f`, `7h`) and for the two diagonals
   (`7a`, `7c`). The same Lemma 1.5 applies to each zero curve; it runs in minutes on the remote machine.
3. Task 3: a local sieve on the large-content region of the dependence inequality.
4. Push Theorem L into the census pipelines of the search tracks as a first filter.

## Reproduction

From the repository root (the `.sage` files with the project's Sage wrapper). Logs of the runs used for
Theorem 1.4 are in [`out/`](out/).

~~~sh
sage seven/marks/classify_translates.sage 7b     # and 7d, 7a, 7g: Theorem 1.4 (4-8 min each on a fast machine)
nice -n 19 .venv/bin/python -B seven/marks/local_filter.py     # Theorem L on the census (2 s)
nice -n 19 .venv/bin/python -B seven/marks/census_classes.py   # section 1.7 (5 s)
~~~
