# The semi-magic cube fourfold: the general framework at work

Stage V, test case. Notation, theorems and status labels are those of [`FRAMEWORK.md`](FRAMEWORK.md).
Credit: the cube problem's earlier results are from the owner's earlier cube attack (paused, Dec 2026),
previously unpublished, summarised in [`../prior/cubes/REPORT.md`](../prior/cubes/REPORT.md). Every
statement used below is recomputed here unless it is explicitly cited as unrefereed earlier work.
Scripts are in `general/scripts/` and their outputs in `general/data/`.

## Outcome

1. **The fourfold as a Kummer cover** (§1).
   - Through the earlier attack's reindexing, semi-magic squares are additive grids `M_rs = P_r + Q_s`.
     Their nine cell forms are the graphic arrangement of the complete bipartite graph `K_{3,3}` in
     `P^4`.
   - Semi-magic squares of cubes are the `(Z/3)^8`-Kummer cover `X ⊂ P^8` of `P^4` along these nine
     hyperplanes: four diagonal cubics, `ω_X = O(3)`, degree 81.
   - The arrangement is **unimodular** (graphic). It has 9 dense lines (the rectangles) and 6 dense
     points (the subgraphs `K_{2,3}`), and no dense flat of codimension 2.
   - *Status: written proof, unrefereed.*
2. **Singularities, `p_g`, Kodaira dimension** (§1.3).
   - `X` has canonical singularities along 81 elliptic curves, nine over each rectangle line:
     transversally the cone over the Fermat cubic surface.
   - It has **54 log-canonical, non-canonical points**: cones over threefolds that are complete
     intersections of two cubics in `P^5`.
   - Hence `p_g` of a resolution is **114**, not `h⁰(ω_X) = 161`. This is computed two ways (adjoint
     formula, and the rank of the evaluation at the 54 points), and they agree exactly.
   - A resolution is of general type, with `vol(K) ≥ 6075`.
   - *Status: written proof, unrefereed; `p_g` by exact computer algebra.*
3. **Theorem L3 (lines)** (§3).
   - Up to the 72 grid symmetries, the lines of `P^4` whose lifts have genus ≤ 1 form **27 families**:
     3 with rational lifts and 24 with genus-one lifts.
   - **Exactly one family is non-degenerate**, the one-parameter *Latin family*. It lies in the
     zero-sum hyperplane `s = ΣP + ΣQ = 0`, and its obstruction is trivial exactly on the image of the
     rational points of the **Fermat cubic**.
   - Hence **no line carries a semi-magic square of nine distinct non-zero rational cubes (signs
     allowed) on a lift of genus ≤ 1**. The same holds over `Q(ζ_3)`.
   - Over quadratic fields where the Fermat cubic has positive rank (`Q(√±2)`, `Q(√±5)`, …) the family
     carries infinitely many such squares. There is an explicit example over `Q(√−2)`.
   - *Status: computer algebra (exact enumeration) plus written proof of the reduction and of the
     arithmetic, unrefereed.*
4. **Theorem K3 (smooth conics)** (§4).
   - Up to symmetry, the smooth conics whose lifts have genus ≤ 1 form 63 orbits.
   - Exactly **2 are non-degenerate**. Both are isolated conics over `Q` with genus-one lifts, and on
     each two cells are in the **fixed ratio 2**. The obstruction class is `2 ∈ Q*/Q*³`, so neither
     carries a rational point with non-zero entries.
   - *Status: computer algebra (exact enumeration, re-run in exact rational arithmetic) plus written
     proof of the reduction, unrefereed.*
5. **Known curves recomputed** (§5) with Theorem 2.1 and Proposition 3.2. A new detail: the elliptic
   curve through six flex tangents has components defined over exactly `Q(ζ_9)`, with obstruction class
   `ω ∈ Q(ζ_3)*/Q(ζ_3)*³`.
6. **Answers to the comparison questions** (§6).
   - In the cube case the obstruction mechanism of the squares (local constants = arrangement minors,
     non-trivial at 2) is **absent**: the arrangement is unimodular and `d` is odd.
   - Curves with trivial obstruction class do occur over `Q`. One is the earlier attack's rational
     quartic; others are its three genus-one curves with Fermat normalisation, and Klein's
     repeated-row family.
   - None of them carries a non-degenerate rational point. The reasons are global or come from the base
     curve, not local classes: a base conic without real points, **Euler's theorem `x³ + y³ + z³ ≠ 0`**
     (the zero-sum hyperplane), or degeneracy.

No semi-magic square of nine distinct positive (or signed) rational cubes was found or claimed.

## 1. The fourfold

### 1.1 Additive grids and the arrangement

By the reindexing proposition of the earlier attack, a 3×3 semi-magic square is the same as an additive
grid `A_rs = P_r + Q_s` (`r, s ∈ {0,1,2}`): cell `(i, j)` of the square is `A_{1−i−j, i−j+2}`, indices
mod 3. The six row and column sums of the square are the six *transversal* sums of the grid (perfect
matchings of `K_{3,3}`). All of them equal `s = ΣP + ΣQ`.
- Value space: `P^4 = P(F^6 / F·(1,1,1,−1,−1,−1))`.
- With vertex values `u_r = P_r` and `u_{3+s} = −Q_s`, the cell form is `M_rs = u_r − u_{3+s}`. The nine
  hyperplanes form the graphic arrangement of `K_{3,3}`.
- Relations: the 4-cycles (rectangles) `M_rs + M_{r's'} = M_{rs'} + M_{r's}`, four independent ones.
- `X = {x ∈ P^8 : x_rs³ = M_rs}` is the complete intersection of the four rectangle cubics
  `x_00³ + x_rs³ = x_0s³ + x_r0³`. With `d = 3`, `n = 4`, `k = 9`, Lemma 1.1 gives `ω_X = O(3)`, and
  `deg X = 81`.

**Flats.** A flat is a set of cells closed in the graphic matroid, i.e. the edges inside the blocks of
a partition of the six vertices into connected blocks; its rank is `6 − #blocks`.
- Dense flats of codimension ≥ 2: the **9 rectangle lines** (4-cycles; rank 3, so lines in `P^4`) and
  the **6 `K_{2,3}`-points**. The point of a vertex `v` is `u = indicator of v`: there the six cells not
  at `v` vanish and the three cells at `v` equal `±1`.
- There are no dense flats of codimension 2: a rank-2 flat is two edges, whose matroid is
  disconnected.
- Each rectangle line passes through two `K_{2,3}`-points, and each `K_{2,3}`-point lies on three
  rectangle lines.
- Computed in `eigen_pieces.py` (`cube_dense_flats` in `data/eigen_pieces.json`).

**Unimodularity.** Graphic matroids are regular, so every maximal minor of the arrangement matrix is
`0` or `±1`. Consequences:
- every constant that Lemma 3.5 and Proposition 5.2 of the framework attach to a point of the
  arrangement is `±1`, a cube;
- for `d = 3` the arrangement itself contributes no cube class, in contrast with the grid determinants
  2, 3, 4 of the squares.

**Degenerate locus.** A grid is degenerate when an entry is zero or two entries coincide: 9 cell
hyperplanes, 3 + 3 hyperplanes `P_r = P_{r'}`, `Q_s = Q_{s'}`, and 18 hyperplanes
`M_rs = M_{r's'}` (`r ≠ r'`, `s ≠ s'`), 33 in all.

**Lemma Z (the zero-sum hyperplane).** A rational point of `X` over the hyperplane `s = 0` has a zero
entry. The same holds over `Q(ζ_3)`.

*Proof.* Each row of the semi-magic square is a transversal, so its three cubes sum to `s = 0`.
Euler's case of Fermat's Last Theorem says that `a³ + b³ + c³ = 0` has no solution in non-zero
rationals, and none in `Q(ζ_3)` either, since `x³ + y³ = z³` has rank 0 there and its 9 torsion points
are the flexes. ∎

*Status: written proof from classical theorems.* Positivity forces `s > 0` in any case; the lemma
matters for signed squares and for curves.

### 1.2 What the genus criterion says for this fourfold (Corollary 2.2 with `d = 3`)

- A lift of genus 0 needs `B ∈ {0, 2}`; a lift of genus 1 over a rational base needs `B = 3` with
  signature `(3,3,3)`; over an elliptic base it needs `B = 0`.
- Contacts of order divisible by 3 (flex-type contacts, or passing through a flat where the forms vanish
  to order 3) do not count as branch points.
- The real place never obstructs (Proposition 3.2(d)), and when `κ = 1` exactly one component is
  defined over `Q`.
- Over `Q`, a genus-one lift with `B = 3`, `|W| = 9` and trivial `κ` is a diagonal cubic
  `αx³ + βy³ + γz³ = 0`. Its Jacobian is `x³ + y³ = αβγ`, i.e. `y² = x³ − 432(αβγ)²`.

### 1.3 Singularities, geometric genus, Kodaira dimension

By Lemma 1.1(b), `X` is singular exactly over the points where the vanishing cells contain a cycle of
`K_{3,3}`.
- **Over the 9 rectangle lines.** Over a general point of a rectangle line there are 81 points of `X`.
  On the line the five other cell forms restrict to three distinct linear forms (two of them twice, with
  ratio 1), vanishing at three points. By Remark 2.3 the singular locus over the line is therefore nine
  elliptic curves (`|W| = 9`, `B = 3`). Locally `X ≅ {x_a³ + x_b³ = x_c³ + x_e³} × C`, the cone over the
  Fermat cubic surface: canonical, not terminal. A fifth vanishing cell independent of the rectangle
  only adds a smooth factor.
- **Over the 6 `K_{2,3}`-points** there are 9 points of `X` each, 54 in all. Locally `X` is the affine
  cone over the threefold `S ⊂ P^5` cut out by the two diagonal cubics of the two independent
  rectangles of `K_{2,3}`.
  - `ω_S = O_S`, and `S` is singular at its 9 points over the three rectangle lines.
  - Blowing up the vertex gives exceptional divisor `S` with discrepancy `−1` (Kollár, *Singularities
    of the MMP*, §3.1): **log canonical, not canonical**.

**Proposition C1.** A resolution `X̂` of `X` has `p_g = 114`. The holomorphic 4-forms live in the
pieces `a` with:
- `|supp a| = 9` and exponents `(1,1,1,2,2,2,2,2,2)` (78 characters, contributing 78), or
- `|supp a| = 8` and exponents `(1,2,2,2,2,2,2,2)` (36 characters, contributing 36).

The constant `h⁰(ω_X) = C(11,3) − 4 = 161` exceeds it by 47, the number of independent conditions
imposed by the 54 non-canonical points.

*Proof and checks.*
- Proposition 4.4 of the framework, evaluated exactly by `eigen_pieces.py`, gives 114.
- Independently, a section of `ω_X = O_X(3)` extends holomorphically over a point of discrepancy `−1`
  iff it vanishes there, and over the canonical singularities it always extends. So
  `p_g = 161 − rank(evaluation of the 165 cubic monomials at the 54 points)`. The rank is **47**
  (`cube_pg_check.sage`, exact over `Q(ζ_3)`, which also checks that the 54 points are singular points
  of `X`).

*Status: written proof sketch, unrefereed; both numbers exact computer algebra.*

**Proposition C2 (general type).** Let `X'` be the blow-up of the 54 points. It has canonical
singularities, `K_{X'} = σ*O(3) − ΣE_i`, and

  `h⁰(mK_{X'}) ≥ h⁰(O_X(3m)) − 54 · length(O_{X,p}/m_p^m) = (81·81 − 54·9) m⁴/24 + O(m³)`,

using that `deg X = 81` and each cone has multiplicity `deg S = 9`. So `vol(K_{X̂}) ≥ 6075 > 0`, and
`X̂` is of general type.

*Status: written proof, unrefereed.* Lang's conjecture then predicts that rational points are not Zariski
dense and that curves of genus ≤ 1 lie in a proper closed subset. Families of such curves (§3) are
allowed there: they sweep surfaces that are not of general type.

## 2. Reduction of lines and conics to configurations of six points

A linear subspace `L ⊂ P^4` of dimension `m` is a subspace `U ⊂ F^6` of dimension `m + 1` containing
`(1, …, 1)`. A basis `(1, e_1, …, e_m)` attaches to every vertex `v` a point `w_v ∈ F^m`, well defined up
to affine transformations. On `L`, in the coordinates of that basis, the cell form `M_rs` is the linear
functional `w_r − w_s`.

- **Lines** (`m = 2`): `M_rs` vanishes identically iff `w_r = w_s`; otherwise it vanishes at the single
  point of `ℓ` given by the *direction* of `w_r − w_s`.
  - So `B(ℓ)` is the number of directions among the non-zero differences `w_r − w_s` (row point minus
    column point). Lifts of genus ≤ 1 occur iff there are at most three directions (Remark 2.3).
  - Up to `GL_2`, three directions are `(1,0)`, `(0,1)`, `(1,1)`.
- **Smooth conics** (`m = 3`): a conic `C` in the plane `L` meets a cell hyperplane not containing `L` in
  two points or one tangent point. The order is 1 or 2, never divisible by 3, so every such point is a
  branch point.
  - Genus ≤ 1 iff all intersections lie in at most three points of `C`, put at `t ∈ {0, 1, ∞}` of the
    Veronese parametrisation `(t², tu, u²)`.
  - A functional restricts to a binary quadratic with roots in `{0, 1, ∞}` iff it is proportional to
    one of six vectors: `tu`, `t(t−u)`, `u(t−u)` (two simple zeros) or `t²`, `u²`, `(t−u)²` (one double
    zero).
  - `B = 2` gives genus 0 and `B = 3` gives genus 1, whatever `|W| ∈ {3, 9}` is.

In both cases a candidate is a colouring of the nine cells by directions (or `0`, an identically zero
cell). The points `w_v` then solve a linear system. The scripts enumerate all colourings, keep those
realised **exactly** by the generic member of their solution space (no forced extra zero), with the six
points affinely spanning `F^m`, and reduce modulo the symmetries.

## 3. Lines: Theorem L3

**Theorem L3.**
(a) Up to the 72 grid symmetries (row and column permutations, transposition) and relabelling of the
directions, the lines of `P^4` with a lift of genus ≤ 1 to `X` form the 27 families of the table:
3 with `B = 2` (rational lifts) and 24 with `B = 3` (genus-one lifts, `|W| = 9`, 729 components).
(b) All of them are degenerate except family 4, the **Latin family**
`L_{(a:b)}`, `(a : b) ∈ P¹`, whose grid on the line `(X : Y)` is

```
   aX          −(a+b)Y      −b(X+Y)
   bY          −a(X+Y)      −(a+b)X
   (a+b)(X+Y)   bX           aY
```

The three direction classes are three disjoint transversals (a Latin square). They vanish at
`X = 0`, `Y = 0` and `X + Y = 0`.

(c) `L_{(a:b)}` is non-degenerate iff `ab(a+b)(a−b)(a+2b)(2a+b) ≠ 0`. It lies in the zero-sum
hyperplane `s = 0`.

(d) For `(a : b) ∈ P¹(Q)` the obstruction `κ` is trivial iff `a/b` and `−(a+b)/b` are both cubes. This
means `(α : β : 1)` with `α³ = a/b`, `β³ = −(a+b)/b` is a rational point of the Fermat cubic
`α³ + β³ + 1 = 0`. Every such point is degenerate.
- So every non-degenerate rational Latin line has non-trivial `κ`. Its classes are generated by those
  of `a/b` and `(a+b)/b`; for `(1 : 2)` they are `2` and `3`.
- By Proposition 3.2(c), it carries no rational point of `X` with non-zero entries.
- The same holds over `Q(ζ_3)`.

(e) **Consequently no line of `P^4` carries a rational point of `X` with nine distinct non-zero entries
on a lift of genus ≤ 1**, whatever the signs.

(f) Over a number field `K`, the non-degenerate `K`-points on Latin lines with trivial `κ` are given by
pairs of `K`-points `(α, β, 1)`, `(x, y, z)` of the Fermat cubic `x³ + y³ + z³ = 0`, with root grid

```
   αx   βy   z
   y    αz   βx
   βz   x    αy
```

which is additive modulo the two Fermat equations. When `x³ + y³ = z³` has positive rank over `K`,
this gives infinitely many semi-magic squares of nine distinct non-zero cubes of elements of `K`, all
with magic sum 0.
- By the quadratic-twist formula `rank E(Q(√D)) = rank E(Q) + rank E^{(D)}(Q)` for `E: y² = x³ − 432`,
  this happens for squarefree `D ∈ [−30, 30]` exactly when `D ∈ {±2, ±5, ±6, ±11, ±14, ±15, ±17, ±23,
  ±26, ±29}` (each twist has rank 1).
- Example over `Q(√−2)` (multiply the roots by 20; `t = √−2`):

```
   9t+15     −9t+15    −20
   −t+16     −10t−20   −7t+17
   10t−20    t+16      7t+17
```

  Its nine cubes are distinct and non-zero, and they form an additive grid, hence a semi-magic square
  after the reindexing of §1.1, with magic sum 0.

*Proof.*
- (a), (b), (c): §2 reduces the classification to the colourings by three directions. `cube_lines.py`
  enumerates all `4^9` colourings exactly (sympy nullspaces), keeps the exactly realised ones with the
  six points spanning the plane, and reduces modulo the 72 × 6 symmetries.
  - It finds 27 orbits, and tests degeneracy as identities on the whole solution space.
  - The genus comes from Remark 2.3.
  - (c) and the zero-sum property are identities (`latin_family.sage`): the three colour classes are
    transversals whose coefficients sum to zero.
- (d): Remark 3.3. On a rational line the three special points are rational, because each is cut out by
  a `Q`-rational set of cells, and the cells of one class restrict to `λ_c · L_i`.
  - The relation group `N` is generated by within-class differences, so `κ = 1` iff all within-class
    ratios are cubes.
  - In every class the coefficients are `a`, `b`, `−(a+b)` up to sign, so this is the Fermat
    condition.
  - The Fermat cubic has rank 0 over `Q`, with the three points `αβ(α³+1) = 0` and the point at
    infinity, all degenerate; over `Q(ζ_3)` it has rank 0 and its 9 points are the flexes, also
    degenerate (`latin_family.sage`: ranks by Sage, exact).
- (e) follows from (a)–(d) and Proposition 3.2(c). Degenerate families have no non-degenerate points.
  Rational points over cell zeros are degenerate.
- (f) is the identity checked in `latin_family.sage`, with the explicit `Q(√−2)` example verified
  exactly. ∎

*Status: computer algebra (exact) plus written proof, unrefereed.*

| # | colouring (grid rows; digit = direction, 0 = zero cell) | B | lift genus | family dim | degenerate because |
|---|---|---|---|---|---|
| 1 | `111/111/222` | 2 | 0 | 1 | equal columns |
| 2 | `000/111/222` | 2 | 0 | 0 | 3 zero cells; equal columns |
| 3 | `112/112/221` | 2 | 0 | 0 | equal rows; equal columns |
| 4 | `123/231/312` | 3 | 1 | 1 | **non-degenerate** (Latin family; zero sum) |
| 5 | `111/111/223` | 3 | 1 | 2 | equal columns |
| 6 | `111/222/333` | 3 | 1 | 2 | equal columns |
| 7 | `001/111/223` | 3 | 1 | 1 | 2 zero cells; equal columns |
| 8 | `011/111/233` | 3 | 1 | 1 | 1 zero cell; equal columns |
| 9 | `012/113/232` | 3 | 1 | 1 | 1 zero cell |
| 10 | `111/223/223` | 3 | 1 | 1 | equal rows; equal columns |
| 11 | `111/223/332` | 3 | 1 | 1 | equal columns |
| 12 | `112/112/223` | 3 | 1 | 1 | equal rows; equal columns |
| 13 | `112/112/231` | 3 | 1 | 1 | equal rows |
| 14 | `112/112/233` | 3 | 1 | 1 | equal rows |
| 15 | `112/112/331` | 3 | 1 | 1 | equal rows; equal columns |
| 16 | `112/113/231` | 3 | 1 | 1 | one coincidence `M_rs = M_{r's'}` |
| 17 | `112/221/331` | 3 | 1 | 1 | equal columns |
| 18 | `112/223/331` | 3 | 1 | 1 | equal columns |
| 19 | `001/001/223` | 3 | 1 | 0 | 4 zero cells; equal rows; equal columns |
| 20 | `001/110/223` | 3 | 1 | 0 | 3 zero cells; equal columns |
| 21 | `001/223/223` | 3 | 1 | 0 | 2 zero cells; equal rows; equal columns |
| 22 | `001/223/332` | 3 | 1 | 0 | 2 zero cells; equal columns |
| 23 | `011/233/233` | 3 | 1 | 0 | 1 zero cell; equal rows; equal columns |
| 24 | `011/233/322` | 3 | 1 | 0 | 1 zero cell; equal columns |
| 25 | `012/103/230` | 3 | 1 | 0 | 3 zero cells; 3 coincidences |
| 26 | `012/113/321` | 3 | 1 | 0 | 1 zero cell; 1 coincidence |
| 27 | `112/231/323` | 3 | 1 | 0 | 1 coincidence `M_rs = M_{r's'}` |

Full data: `general/data/cube_lines.json`, including the bases of the solution spaces and every
degeneracy identity.

**Comparison with the squares** (refereed line theorem, `reviews/surfaces-invariants/`):
- *Squares:* there are 57 non-degenerate low-genus lines. Each is isolated (a line through two crossing
  points) and blocked by a *fixed* non-square ratio of two cells. That ratio is a grid determinant,
  hence a local class.
- *Cubes:* there is one non-degenerate family, moving in a pencil. Its obstruction class varies, and
  the set where it vanishes is the set of rational points of the Fermat cubic. The block is Euler's
  theorem, a global fact (rank 0 of `y² = x³ − 432`), not a local class. This is Proposition 3.4 of the
  framework at work.

## 4. Smooth conics: Theorem K3

**Theorem K3.** Up to the grid symmetries and the permutations of the three special points, the smooth
conics of `P^4` with a lift of genus ≤ 1 form **63 orbits**: one with `B = 2` (rational lifts) and 62
with `B = 3` (genus-one lifts). Of the orbits, 55 are isolated conics and 8 are families of dimension 1
or 2. All are degenerate except two. These are
isolated conics (no moduli) over `Q`, with `B = 3`, genus-one lifts, `|W| = 9` and 729 components. In
the Veronese parameter `(t : u)` their grids are

```
K1:   2tu       tu        t²              K2:   tu        2tu       −(t−u)²
      −t(t−u)   −t²       −tu                   t(t−u)    t²        −u²
      u²        −u(t−u)   (t−u)²                −u(t−u)   u²        −t²
```

On each, two cells are in the fixed ratio 2: `M_00 = 2M_01` on K1 and `M_01 = 2M_00` on K2. So
`κ(N) = ⟨2⟩ ⊂ Q*/Q*³`, and neither carries a rational point of `X` with non-zero entries
(Proposition 3.2(c)). Neither lies in the zero-sum hyperplane. Both have a pair of cells of opposite
sign (`t²` and `−t²`), so neither meets the positive chamber in any real embedding. Over `Q(∛2)` the
obstruction vanishes and the lift is the Fermat cubic itself. That curve has rank 0 over `Q(∛2)`, with
6 torsion points ([`PART2.md`](PART2.md) §4), so K1 and K2 carry only finitely many points there.

*Proof.* §2 and `cube_conics.py`.
- The enumeration first ran with pruning modulo the prime `2^31 − 1` (80,404 nodes, 9,816 exact
  colourings, 63 orbits).
- It was re-run in exact rational arithmetic (`--exact`).
- Every orbit representative was re-derived over `Q` with sympy: solution space, exactness, spanning,
  degeneracy and `B`.
- The obstruction classes come from `known_curves.py`. ∎

*Status: computer algebra (exact) plus written proof of the reduction, unrefereed.* Data:
`general/data/cube_conics.json`.

**Where the classification stops.** Lines and smooth conics are complete. For rational base curves of
degree ≥ 3 the same reduction applies (the restricted cell forms must have all roots of order prime to
3 in at most three points). But the forms are no longer linear in the points `w_v`, so the enumeration
becomes a polynomial system.

What the earlier attack covered:
- finite-field censuses with lifting at good primes: rational curves of root degree 4 to 8 with
  birational cubing (`B = 0`), and genus-one curves over rational value curves of value degree up to
  16 at 5, 13 at 7 and 11 at 11;
- the twisted cubics in root space excluded by its manuscript.

All of this is unrefereed and not redone here. Planar curves of any degree can be treated plane by plane
(framework §5.3(4)). The planes that matter are those where several cell forms restrict to proportional
forms, as for the six flex tangents of §5.

## 5. The known curves, recomputed

`known_curves.py` and `latin_family.sage` apply Theorem 2.1 and Proposition 3.2 with `d = 3`.

| curve (source) | base curve | `B` | `\|W\|` | lift genus | obstruction `κ` / field | rational points |
|---|---|---|---|---|---|---|
| Elliptic curve through six flex tangents (earlier attack §1) | Fermat cubic in a plane over `Q(ζ_3)`; the nine cells restrict to six flex tangents, contact 3 | 0 | 9 | 1 (étale) | `κ(N) = ⟨ω⟩ ⊂ Q(ζ_3)*/Q(ζ_3)*³`, from the proportional pairs `M_{i1} = ω M_{i−1,0}`; components defined over exactly **`Q(ζ_9)`** | none over `Q(ζ_3)` off the arrangement |
| Rational quartic (earlier attack §13, §19) | rational curve of value degree 12 over `Q`; normalisation the conic `Y₀² + Y₀Y₁ + Y₁² = −3S²` | 0 | 1 | 0 | trivial; one `Q`-component | none: the conic has no real point |
| Mixed quartic and plane conic (earlier attack §20) | same conic, over `Q(√3)` | 0 | 1 | 0 | trivial over `Q(√3)` | none in either real embedding |
| Degree-3 value curve (earlier attack §31) | rational cubic over `Q`, special points `t = 0, 1, ∞` | 3 | 9 | 1 | `κ(N) = ⟨3⟩`; components need `∛3` (real form over `Q(∛3)`) | none off the arrangement |
| Three rational embedded genus-one curves of value degree 5, 10, 13 (earlier attack §29–30) | rational over `Q` | 3 | 9 | 1 | trivial; normalisation `u³ − v³ = w³` over `Q` | three each, all degenerate (they lie in `s = 0`: Lemma Z) |
| Klein's control (earlier attack §31) | line in the hyperplane `P_0 = P_1` | 3 | 9 | 1 | trivial; `Q`-component `y³ − x³ = 7`, rank 1 | infinitely many, all degenerate (two equal rows); family 5 of the line table, up to transposition |
| Latin lines (§3) | lines in `s = 0` | 3 | 9 | 1 | varies; trivial only on the Fermat locus | none non-degenerate over `Q` or `Q(ζ_3)`; infinitely many over `Q(√−2)` |
| Conics K1, K2 (§4) | conics over `Q` | 3 | 9 | 1 | `⟨2⟩` | none with non-zero entries |
| Gaussian squares and twists (earlier attack §22) | the quartic on quadratic twists of `X` by a row or column transposition | 0 | 1 | 0 | trivial on the twist | infinitely many rational points of the twist (`Q(√d)`-points of `X`) for the norm lists `d = −3m`, `d = −m` there |

**The Fermat example in detail.** Its plane is `M_ij = ω^i H + (T, ωT, U)_j`, and `C` is
`T³ + U³ + H³ = 0`.
- Each cell form vanishes on `C` at one flex with multiplicity 3, so `B = 0`.
- By Theorem 2.1(d), `W` embeds in `Pic⁰(C)[3]` and is generated by differences of six flexes. Six
  distinct points of `E[3]` do not lie in one coset of a subgroup of order 3, so `|W| = 9`. This is the
  argument of the earlier attack.
- The point `(1 : −1 : 0)` lies on `C`, is smooth, is `Q(ζ_3)`-rational and is off the arrangement.
  There the cell values are `1`, `ω`, `−1` in the three columns.
- By Remark 3.3, `κ(a) = ω^{Σ_i a_{i1}}`, and the relation `M_01/M_20 = ω` shows that `κ` is onto
  `⟨ω⟩`. Since `ζ_9 ∉ Q(ζ_3)`, the components are defined over `Q(ζ_3, ω^{1/3}) = Q(ζ_9)`
  (Proposition 3.2(a)).

*Status: written proof, unrefereed.*

## 6. What the comparison says about the squares question

**Q1. Is there a general reason why every low-genus curve found on a seven-square surface has
non-trivial obstruction class?** Part of the reason is visible in the framework. Two parts remain open.

1. *Isolation.* A seven-square surface is of general type, so its curves of genus ≤ 1 do not move. Each
   curve's `κ` is a single constant class. By Theorem F (refereed, `reviews/ns-field/`), that class lies
   in `Γ_A = ⟨−1, 2, 3⟩`.
2. *Local constants.* Lemma 3.5 of the framework is the general form of Lemma F of
   `search/low-degree/PART2.md` (refereed, `reviews/low-degree-part2/`). At every rational place over a crossing point, `κ` is a product of
   grid determinants. Every non-trivial class of `⟨−1, 2, 3⟩` is a non-square in `Q₂`
   (Proposition L there).
   - So any curve whose obstruction is assembled from rational places over crossing points carries a
     2-adically non-trivial class unless the determinants cancel. Theorem P of `search/low-degree`
     confines such cancellation to the four lines through `(1 : 0 : 0)`.
   - The framework adds that this mechanism belongs to **non-unimodular arrangements with even
     exponent**. The cube fourfold is unimodular with odd exponent, the mechanism disappears there, and
     trivial classes appear at once (Q2). This is the structural explanation of the observed pattern for
     the curves the mechanism covers.
3. *What is not explained* (open). Curves whose obstruction does not come from rational places over
   crossing points:
   - three or four free odd places;
   - genus-one curves with `B = 0`;
   - singular lifts with `Y² ≥ 0`, which Theorem F does not see.

   The framework reformulates the remaining question as a lattice problem. For a negative curve `Y` over
   `Q`, the pieces `e_a[Y]` (`a ∈ N(C)`) are orthogonal, and those with `a ≠ 0` lie in negative-definite
   lattices. By F2, `e_a[Y]` is a Galois eigenvector of character `κ(a)`. Hence `κ(C) = 1` iff
   `[Y] ∈ ⊕_{a∈N(C)} NS_a^{Gal}`. The Picard track has computed the Galois-invariant sublattices (ranks
   30 to 36) and treated degree `K·Y ≤ 4` (Proposition G1 of `surfaces/picard/`). Extending this to the
   whole band of the Theorem F review (`−2 − K·Y ≤ Y² ≤ −1`, `K·Y ≤ 447`), piece by piece over the
   relevant `N(C)`, would settle the negative half.

**Q2. Does the cube case contain a curve with trivial obstruction class and non-degenerate rational
points?**
- **Over `Q`: no such curve is known.** Lines and smooth conics are now excluded (Theorems L3, K3).
- Curves with trivial class do occur over `Q`, unlike on the seven-square surfaces:
  - the rational quartic of the earlier attack;
  - its three genus-one curves of value degree 5, 10, 13;
  - Klein's family.
- What stops each of them is **not** a local class:
  - a base conic without real points (the quartic);
  - Euler's theorem on the zero-sum hyperplane (the three genus-one curves, the Latin lines; Lemma Z);
  - degeneracy (Klein: rank 1, but two equal rows).
- **Over number fields and on twists: yes.** Examples:
  - the Latin lines over `Q(√−2)` and the other fields listed in Theorem L3(f);
  - the quartic on quadratic twists of `X` (earlier attack §22), giving the Gaussian squares.

  The conics K1, K2 are not an example: their obstruction vanishes over `Q(∛2)`, but the lift has rank 0
  there (`PART2.md` §4), so they carry only finitely many points.

The structural features that allow trivial classes:
- (i) a unimodular arrangement with odd exponent: no local constants and no sign class;
- (ii) dimension 4: low-genus curves move in families, and Proposition 3.4 turns the obstruction into
  rational points on a smaller Kummer cover, here the Fermat cubic, whose arithmetic is global;
- (iii) symmetric curves descending to twists.

What the squares project can take from this:
- Lemma 3.5 says exactly where trivial classes could come from: curves whose relevant places avoid the
  crossing points, or sit over the four lines of Theorem P.
- On the seven-square surfaces, families of genus ≤ 1 curves do not exist, so (ii) never applies. It
  does apply on the six-square K3 surfaces and on the K3 and Enriques quotients, where Proposition 3.4
  is the right tool for the obstruction of a pulled-back family.
- Twists (iii) produce points over quadratic fields, not over `Q`. They explain number-field families
  such as the hourglass conics over `Q(√3)`, not rational ones.

## Reproduction

From the repository root (`.venv` is the repository Python; `sage` is the project's Sage 10.10):

| command | what | time |
|---|---|---|
| `.venv/bin/python general/scripts/cube_lines.py` | line classification, `data/cube_lines.json` | 30 s |
| `.venv/bin/python general/scripts/cube_conics.py` (`--exact` for exact arithmetic) | conic classification, `data/cube_conics.json` | 2 min modular, 16 min exact |
| `.venv/bin/python general/scripts/eigen_pieces.py` | `p_g` by the adjoint formula for squares and cubes, `data/eigen_pieces.json` | 20 s |
| `sage general/scripts/cube_pg_check.sage` | independent `p_g = 114` (rank 47 at the 54 points) | 10 s |
| `sage general/scripts/latin_family.sage` | Latin family: identities, Fermat locus, ranks, `Q(√−2)` example | 15 s |
| `.venv/bin/python general/scripts/known_curves.py` | Theorem 2.1 / Proposition 3.2 on the known curves | 5 s |
