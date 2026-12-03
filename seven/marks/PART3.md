# Seven-square marks, part 3: all eight configurations, and the all-equal point

**Outcome.**

1. **Constant classes, all eight configurations (Theorem 1).** On every seven-square surface, a curve
   of geometric genus ≤ 1 along which two different complete lines have constant classes is degenerate
   or lies over one of finitely many explicit plane curves (§1). The theorem is stated first on the
   class-trivialising covers, and the list on `X_A` is derived from it: lines, conics, `Φ` and the `7d`
   quintic. Every image fails the 2-adic filter, so none carries a rational board.
   - On `7f` no non-degenerate curve occurs at all.
   - **Corollary 2.** On any plane curve only finitely many boards have prescribed classes of two complete
     lines. On `7a`, `7b`, `7d`, `7g` it is enough to prescribe the class of one of the two parallel
     lines.
2. **The all-equal point `(1:0:0)` (Theorem 3, proved here, degree-free).**
   - Every geometrically integral curve over `Q` with **a `Q`-rational place of its normalisation above
     `(1:0:0)`** (a rational branch there) has **all relation constants trivial**. Mere incidence is not
     enough: `m D² = 8 S²(m + S)` passes through `(1:0:0)` only along two conjugate branches and has a
     non-trivial constant (§2.2, Remark). Its whole lift to any seven-square surface is defined over `Q` and
     has rational points above `(1:0:0)`.
   - Hence a non-degenerate curve with a rational branch at `(1:0:0)` whose lift has a component of
     genus 0, or of genus 1 with positive rank, **carries infinitely many rational seven-square boards**.
   - Together with Theorem L (every board-carrying curve passes 2-adically within `1/8` and 3-adically
     within `1/3` of `(1:0:0)`), this makes curves with a rational branch at `(1:0:0)` the natural
     constructive target. For a parametrised rational curve this means `S(t₀) = D(t₀) = 0` at a
     parameter `t₀ ∈ P¹(Q)`; a root `t₀` outside `Q` does not count.
   - None is known: every curve of plane degree ≤ 3 through `(1:0:0)` is degenerate or has lifts of genus
     ≥ 2 (from the line, conic and cubic censuses). All constant-class curves, the quotients' curves and
     Φ miss it.
3. **Part 2 corrected** after its referee's interim and full reports (§4). One further error found and
   fixed: the `7b` entries of part 2's table were in Bremner's orientation, not the canonical one.
4. Not done:
   - task 2(a), the degree-≤ 6 pattern lists cut down by the 2-adic condition;
   - the necessity half of task 2(b) (a first experiment is in [`PART4.md`](PART4.md): it fails for
     `(1:0:0)` itself);
   - task 4, the large-content sieve.

Labels: **proved here** (written proof, unrefereed), **computed** (exact computer algebra), **open**.
Names as in `surfaces/invariants/NAMES.md`; coordinates `(m:S:D)` with cells `m + iS + jD`.

## 1. Constant classes for every pair of complete lines

Part 2 treated two *parallel* complete lines (`7a`, `7b`, `7d`, `7g`). Here: two complete lines `L₁, L₂`
that **intersect**, in a cell `c₀` (row with column, row or column with diagonal, or the two diagonals).

**Set-up (proved here).**

- Write `X_k = M_k/δ_k` for the mark abscissae (middle over step). The plane point is
  `P = v₁ × v₂` with `v_k = M_k − X_k δ_k` (coefficient vectors), bilinear in `(X₁, X₂)`.
- The shared cell is `c₀(P) = const·(X₁ + j₁)(X₂ + j₂)`, with `c₀ = M_k + j_k δ_k`; this is checked
  symbolically for every pair in the script. On `E × E` (mark coordinates `A`, `B`, `x(A) = X₁`,
  `x(B) = X₂`) it has an even divisor.
- So a remaining kept cell `c` has even valuations on a translate `T` iff the form
  `ℓ_c(X₁, X₂) = c·(v₁ × v₂)`, of bidegree `(1,1)`, does.
- Its zero curve `Z_c` is the pullback of a `(1,1)`-curve of `P¹ × P¹`, exactly as in part 2, Lemma 1.5.
  It is nodal over the points of `{0, ±1, ∞}²` on that curve (incl. `(∞,∞)` only without an `X₁X₂` term),
  `Z_c ≡ 2F₁ + 2F₂`, and the Gauss-map bound `T·Z_c ≤ 16 − 2N_c` holds.
- A translate with all intersections even passes through a node of `Z_c`, a point of `Z_c` where `Z_c`
  is tangent to `T`, or (if `ℓ_c` has an `X₁X₂` term) one of the points of `Z_c` over `x = ∞`.
- With two remaining cells, every remaining cell must be even. Candidates are generated from one cell
  with a non-degenerate `Z_c`, and both cells are tested.

[`classify_pairs.sage`](classify_pairs.sage) runs this for every intersecting pair of complete lines, up
to the stabiliser of the configuration. Its tests are the same as in part 2: odd by a modular
certificate, even by an exact divisor, then implicitisation of the plane image. Logs:
[`out/pairs_*.out`](out/).

| Name | Intersecting pairs (up to stabiliser) | Non-degenerate plane images on the cover, all over `Q` | `F(1,0,0)` | On `X_A` ([`xa_status.py`](xa_status.py)) |
|---|---|---|---|---|
| `7a` | `row0&col−1`, `row0&diag+`, `col−1&diag+`, `diag+&diag−` | `m² + S² − D² = 0` | 1 | genus-1 lifts; `col±1`, `diag±` constant |
| `7b` | `row0&col1`, `row0&diag−`, `row1&col1`, `row1&diag−`, `col1&diag−` | `m² + mS − SD + D² = 0` | 1 | genus 1; `row0`, `row1`, `diag−` constant |
| `7c` | `row1&col1`, `row1&diag+`, `row1&diag−`, `diag+&diag−` | `2m + S + D = 0` | 2 | genus 1; `diag±` constant |
| | | `3m + S + D = 0` | 3 | **genus 0, only `diag+` constant** (a line through its triple point) |
| | | `m + S + 3D = 0` | 1 | genus 1; `row1`, `diag+` constant |
| `7d` | `row0&col0`, `row1&col0` | `2m + S = 0` | 2 | **genus 0, only `col0` constant** |
| `7e` | `row1&col0`, `row1&diag−`, `col0&diag−` | `m + S − 2D = 0` | 1 | genus 1; `row1`, `diag−` constant |
| `7f` | `row0&col0`, `row0&diag−` | none | — | — |
| `7g` | `row1&col−1` | `m² − S² − D² = 0` | 1 | genus 1; `row1`, `col±1` constant |
| `7h` | `row1&col1` | `m² − S² − D² = 0` | 1 | genus 1; `row1`, `col1` constant |

Coordinates are those of the canonical representatives. The `7h` conic is the census conic
`m² = S² + D²`, with constant row and column classes, found independently.

**Theorem 1 (proved here; finite part computed; stated on the cover first, as the referee of part 2
asked).**

*On the covers.* Let `A` be any of `7a`–`7h`, `L₁ ≠ L₂` complete lines of `A`, and `c₁, c₂ ∈ Q̄*`. Let
`W_{c₁,c₂}` be the cover of `X_A` that adjoins `√(δ_{L_k}/(c_k c₀))`. Every curve of geometric genus ≤ 1
on `W_{c₁,c₂}` dominating a non-degenerate plane curve lies over:

- one of the images in the table above, for intersecting pairs;
- one of the 17 images of part 2, Theorem 1.4, for parallel pairs on `7a`, `7b`, `7d`, `7g`.

*On `X_A`.* A non-degenerate curve of genus ≤ 1 on `X_A` along which two different complete lines have
constant classes lifts to some `W_{c₁,c₂}` with the same genus, so it lies over one of those images.
Among them, the ones that really have two constant classes on `X_A` are:

| Name | Curves |
|---|---|
| `7a` | the conic `m² + S² − D² = 0` |
| `7b` | the conic `m² + mS − SD + D² = 0`; the lines `2m + D = 0`, `m + S − 3D = 0` |
| `7c` | `2m + S + D = 0`, `m + S + 3D = 0` |
| `7d` | `2m ± D = 0`, `m + S ± 2D = 0`, the quintic of part 2 |
| `7e` | `m + S − 2D = 0` |
| `7f` | none |
| `7g` | the conic `m² − S² − D² = 0`, `m + 2S ± D = 0`, `m + 3S ± D = 0`, `Φ` |
| `7h` | the conic `m² − S² − D² = 0` |

The images `3m + S + D = 0` (`7c`), `2m + S = 0` (`7d`) and `Γ` (`7d`) have only one constant class on
`X_A`, and rational lifts.

**None of the images meets the 2-adic ball around `(1:0:0)`:** `F(1,0,0) ≢ 0 mod 8` in every case, so
`F(1, 8s, 8d) = 0` has no 2-adic solution. Hence none carries a rational seven-square board.

*Proof.* Part 2, Proposition 1.3 (applied on the cover) puts the curve over a translate `T` with all
remaining cells even. Lemma 1.5, applied to each `Z_c`, bounds the direction (`|α|² + |β|² ≤ 8`) and the
candidate set, and the enumeration is exhaustive over them. The status on `X_A` was computed from
explicit parametrisations for the lines and conics; for the quintic and `Φ` it is taken from part 2's
referee. ∎

*Scope.* This classifies **constant-class** curves only. Curves of varying class on `X_A` are not
classified, for example the `7b` line `2m + S = 0` and the conjugate conics
`2m(m+S) ± i((m+S)² − D²) = 0` (part 2, §1.4).

**Corollary 2 (proved here).** Let `A` be any configuration, `L₁ ≠ L₂` complete lines, `c₁, c₂ ∈ Q*`, and
`B` a geometrically integral plane curve over `Q`. Only finitely many rational boards of configuration
`A` on `B` have the classes of `L₁`, `L₂` equal to `c₁`, `c₂`. For two parallel lines (`7a`, `7b`, `7d`,
`7g`) one prescribed class suffices (part 2, Corollary 1.6; boards in the admissible chart).

*Proof.*

1. Boards with these classes are rational points of `W_{c₁,c₂}`.
2. If there were infinitely many, Faltings gives a geometrically integral component of genus ≤ 1 on
   `W_{c₁,c₂}`.
3. By Theorem 1 its image is one of the table curves, and those carry no board. ∎

## 2. The all-equal point `(1:0:0)`

### 2.1 Local structure (proved here)

`(1:0:0)` is the board with all nine entries equal.

- It lies on none of the nine cell lines. It is the common point of the eight coincidence lines
  `S = 0`, `D = 0`, `S = ±D`, `S = ±2D`, `2S = ±D`.
- So every seven-square surface `X_A → P²` is étale over it. Its fibre is the 64 points
  `(x_c) = (ε_c)` with `ε_c ∈ {±1}`, modulo `±1`, all **rational**.
- In the marks model all marks are at the origin there (all steps vanish). Theorem L says rational boards
  lie in the 2-adic ball `|S/m|₂, |D/m|₂ ≤ 1/8` around it. Equivalently, all their marks lie deep in the
  formal group at 2: `v₂(X_L) ≤ −3`. That matches the pole depths at 2 found in the Gram analysis of
  `REPORT.md` §2.

### 2.2 Lemma F at an arbitrary point, and curves through `(1:0:0)`

**Lemma F′ (proved here).** Let `C` be a geometrically integral plane curve over `Q`, `C̃` its
normalisation, and `A` a configuration. For an even set `n` of kept cells write
`∏_{c∈n} l_c = κ_n h_n²` in `Q(C)` (Proposition C2 of `search/low-degree/REPORT.md`). If `P ∈ C̃(Q)` lies
over no cell line, then `κ_n ≡ ∏_{c∈n} l_c(P) mod Q*²`.

*Proof.* Both sides are regular and non-zero at `P`, so `h_n(P) ∈ Q*`. ∎

Lemma F of `search/low-degree/PART2.md` is the analogous statement at crossing points (for relations
avoiding the cells through the point). Lemma F′ is the simpler case of a point off all cell lines.

**Theorem 3 (proved here).** Let `C` be a geometrically integral plane curve over `Q` whose
normalisation `C̃` has a `Q`-rational place `P` above `(1:0:0)` (a rational branch of `C` there). Then:

- (a) every relation constant `κ_n` is trivial;
- (b) every component of the lift of `C` to any seven-square surface `X_A` is defined over `Q` and has a
  rational point over `P`.

Consequently, if `C` is not one of the eight coincidence lines and some component of its lift has
geometric genus 0, or genus 1 with positive Mordell–Weil rank, then `C` carries infinitely many rational
magic squares with seven square entries (configuration `A`):

- all nine entries pairwise distinct, except at finitely many points of `C`;
- the seven kept entries non-zero, except at finitely many points.

Positivity of the two released entries is a real condition not addressed here.

**Remark (incidence is not enough; from the referee's interim report).** The hypothesis is a rational
place of `C̃`, not a rational point of `C`. The cubic `m D² = 8 S²(m + S)`, parametrised by
`(m : S : D) = (1 : t²/2 − 1 : t(t² − 2))`, has a node at `(1:0:0)` with branches `t = ±√2`, so no
rational place lies above it. Along the curve `m(m + S) = t²/2`, so the relation `{(0,0), (1,0)}` has
constant `κ = 2`, which is not trivial. Lemma F′ does not apply at the node because neither branch is
defined over `Q`.

*Proof.*

- (a) At `(1:0:0)` every cell equals `m`, and `n` has an even number of cells. Lemma F′ gives
  `κ_n ≡ m^{|n|} ≡ 1`.
- (b) By Proposition C2 of `search/low-degree/REPORT.md` (refereed), the components are defined over
  `Q(√κ_n)`, which is `Q`. The lift is étale over `(1:0:0)`, so the points over `P` on the normalised
  lift are among the 64 rational points of §2.1.
- **Consequence.** A component of genus 0 with a rational point is `P¹` over `Q`. A component of genus 1
  with a rational point is an elliptic curve over `Q`. Its rational points map to rational points of
  `X_A` over `C`, i.e. to boards whose seven kept entries are squares. Repeated entries occur only on the
  coincidence lines, and zero entries only on cell lines, so finitely many points on `C`. ∎

**What is proved, in the direction of task 2(b).** For a curve `C` over `Q` with a lift of genus ≤ 1:

1. a rational board on `C` implies a point of `C(Q₂)` in the ball `U₂` around `(1:0:0)` and one of
   `C(Q₃)` in `U₃` (Theorem L);
2. a smooth point of `C(Q₂) ∩ U₂` implies trivial classes, for negative curves (part 2, Proposition L3
   with Theorem F);
3. a rational place of `C̃` above `(1:0:0)` implies trivial classes for every curve (Theorem 3). A
   rational point of `C` there is not enough if the branches through it are conjugate (Remark);
4. at most two free odd places plus trivial classes put the crossing odd places of a rational curve on
   one of the lines `S = 0`, `D = 0`, `S = ±D`. These are the four lines through `(1:0:0)` that are
   coincidence lines of every configuration with two complete rows: Theorem P of
   `search/low-degree/PART2.md`, in the scope fixed by its referee (Q-rational odd places over crossing
   points only).

The target statement "a rational curve with a lift of genus ≤ 1 over `Q` and a non-degenerate rational
point has a rational branch at `(1:0:0)`, or has at least three free odd places" is **not proved**, and
[`PART4.md`](PART4.md) finds that its analogue fails for every known infinite family. I found no
argument that turns 2-adic nearness into incidence, and I ran no counterexample search this round.
Theorem 3 supplies the converse-type statement: a rational branch at `(1:0:0)` suffices for trivial
classes and rational points.

### 2.3 Known curves through `(1:0:0)`

A plane curve passes through `(1:0:0)` iff `F(1,0,0) = 0`.

- **Lines.** The lines through `(1:0:0)` are `aS + bD = 0`. On such a line the seven kept cells are
  `m + (ia + jb)D` (in a parameter), with distinct values unless two cells coincide. Coincidence happens
  exactly on the eight coincidence lines. Otherwise there are 7 branch points and rank 6, giving lift
  genus `1 + 64(−1 + 7/4) = 49`. So **no non-degenerate line through `(1:0:0)` has a lift of genus ≤ 1**
  (proved here; agrees with the refereed line theorem).
- **Conics.** The census of smooth conics with lifts of genus ≤ 1 (`search/low-degree/census.json`,
  complete for seven and eight cells, refereed) contains no conic through `(1:0:0)` (computed):
  - of its 104 records with `k ≥ 7` and an equation over `Q`, exactly 25 pass through `(1:0:0)`, all the
    degenerate lines `D = 0` and `S = D`;
  - its 14 conics over quadratic fields all have matrix entry `M_mm = 1`, so they miss `(1:0:0)`.
- **Cubics.** No plane cubic is the image of a curve of genus ≤ 1 on any seven- or eight-square surface
  (`search/branch-census/REPORT.md`, Theorem BC6; unrefereed).
- **Quartics and quintics** known so far: `Φ` (`7g`), the quotients' quartic `Γ` and quintic (`7d`), and
  the quartics of part 2. All have `F(1,0,0) ∈ {1, 5}`.

Hence **no non-degenerate curve of genus ≤ 1 through `(1:0:0)` is known**, and none exists in plane
degree ≤ 3. The cubic part is unrefereed.

**Where to look next (open).** Rational curves with a rational branch at `(1:0:0)`, of degree 4–6 with at
most four odd places. In the branch-pattern systems of `search/branch-census` this is one extra linear
condition: the parametrisation sends a **rational** parameter value `t₀ ∈ P¹(Q)` to `(1:0:0)`, i.e.
`S(t₀) = D(t₀) = 0`. A solution with `S, D` sharing only an irrational root passes through `(1:0:0)`
without a rational branch and is not covered (Remark). By Theorem 3 every solution off the coincidence
lines with a genus-0 lift is a new infinite family of seven-square boards.
The condition costs one parameter, so in the dimension count it is as expensive as one more odd place.

## 3. Task 4

Not started.

## 4. Corrections to part 2 (from its referee, applied in `PART2.md` this round)

Interim report:

1. **Filters at 2 and 3 are necessary conditions only.** The equivalence "κ trivial ⟺ 2-adic ball" is
   withdrawn. Proved: board ⇒ ball point; smooth ball point ⇒ trivial classes (with Theorem F).
2. **Theorem 1.4 scope.** It is not a classification of varying-class curves. The `7b` conjugate conics
   `2m(m+S) ± i((m+S)² − D²) = 0` (relations `A = [1 ± i]B`, field `Q(i)`, genus-1 lifts) are added
   ([`gaussian_conics.sage`](gaussian_conics.sage)).
3. **Priority.** The `7d` quintic and the `7g` quartic `Φ` are not new.

Full report (`reviews/seven-marks-part2/REPORT.md`):

1. **Theorem 1.4** is restated on the fixed-class cover `W_c` (17 images). On `X_A`, 15 have constant
   two-row class: `2m + S = 0` and `Γ` on `7d` have rational lifts and varying class. The omitted `7b`
   line `2m + S = 0` (genus-1 lifts, varying row class) is added.
   - **Error found here while applying this:** the `7b` rows of part 2's table were in Bremner's
     orientation (seventh cell `(−1,−1)`), not the canonical one. Corrected by `D ↦ −D` to `2m + D = 0`,
     `m + S − 3D = 0`, `m² + mS − SD + D² = 0`, which agrees with this part's `7b` conic and with
     [`xa_status.py`](xa_status.py).
   - The seed-based tags "relation curve / class constant" of the logs are not class tests. The class
     on `X_A` is now computed separately.
2. **Proposition 1.2(b)** needs a non-constant half-mark. Constant half-marks give lines through the
   triple point with non-CM genus-1 lifts (`7a`, `3m − S − D = 0`, `j = 21952/9`).
3. **Local filters.** Keep both local filters and `24 | F(1,0,0)`, with singular points allowed. The
   statement at ∞ needs all nine entries positive (example `(8:6:5)` on `7b`). The parametrisation test
   can miss singular plane points (the referee's cubic through the known board). The script stops at
   its depth limit.
4. **Proposition L3** is stated with its two implications and their hypotheses.

## Statements for Lean

1. **Lemma F′:** evaluation of a polynomial identity `∏ l_c = κ h²` at a point where all `l_c ≠ 0`
   (elementary).
2. **Theorem 3(a), finite core:** at `(1, 0, 0)` all nine cell forms equal `m` (`decide`/`ring`).
3. Lines through `(1:0:0)`: the seven values `ia + jb` are pairwise distinct unless `(a:b)` is one of the
   eight coincidence ratios (finite check over the 36 cell pairs).
4. For each table entry, `F(1,0,0) mod 8 ≠ 0` (`norm_num`).

## Next

1. **The constructive target of Theorem 3.** Rational curves with a rational branch at `(1:0:0)`, of
   degree 4–6 with at most four odd places. Ask `search/branch-census` and `ff-census` to add
   `S(t₀) = D(t₀) = 0` with `t₀ ∈ P¹(Q)`: a cheap linear condition on their systems and
   parametrisations. [`PART4.md`](PART4.md) §1 widens the target from `(1:0:0)` to every degenerate
   seed point (Theorem 3′).
2. **Task 2(a)** with the proved direction only:
   - Theorem P survivors;
   - an explicit linear system per pattern and degree;
   - the 2-adic ball condition, as an exact solubility test of `F(1, 8s, 8d) = 0` over each surviving
     family.
3. Task 4 (the large-content sieve of `REPORT.md` (D)).

## Reproduction

~~~sh
sage seven/marks/classify_pairs.sage 7c     # each configuration 7a..7h, a few minutes; logs in out/
sage seven/marks/gaussian_conics.sage       # part 2 correction 2 (seconds)
~~~
