# Curves through the all-equal point: the constructive search

Track `origin` (Stage III). Status labels as in the repository README. Coordinates `(m : S : D)`, cells
`l_c = m + iS + jD` for `c = (i, j)`, configurations `7a`–`7h` as in `surfaces/invariants/NAMES.md`,
`P0 = (1 : 0 : 0)` the board with nine equal entries.

## Outcome

1. **Three plane quartics through `P0` with a rational branch and a lift of genus one exist; all three
   lifts have rank 0.** They are the first non-degenerate curves of the shape required by Theorem 3 of
   `seven/marks/PART3.md`: all relation constants are trivial and every component of the lift is an
   elliptic curve over `Q` with rational points over `P0`, exactly as that theorem says. They give no
   board only because the Mordell–Weil rank is 0 (§5).

   | curve | configuration | parametrisation `(m : S : D)` | lift | elliptic curve | conductor | torsion | rank |
   |---|---|---|---|---|---:|---|---:|
   | `Ω` | `7a` | `((x²+1)(x²+9) : 2x(x²−3) : 4x(x²+3))` | `z1² = x²+1`, `z2² = x²+9` | `y² = X(X+1)(X+9)` | 48 | `Z/4 × Z/2` | 0 |
   | `Ω₂` | `7e` | `((x−2)²(x²+1) : 4(x−3)(x²+1) : 2x(x²−8))` | `z1² = x²+1`, `z2² = x²−8` | `y² = X(X+1)(X−8)` | 24 | `Z/2 × Z/2` | 0 |
   | `Ω₃` | `7c` | `((x²+2)(x²+4) : −(x²+4) − 2x(x²+2) : −(x²+4) + 2x(x²+2))` | `z1² = x²+4`, `z2² = x²+2` | `y² = X(X+2)(X+4)` | 64 | `Z/2 × Z/2` | 0 |

   | curve | plane degree | branch pattern (each mask twice) | odd places | at `P0` |
   |---|---:|---|---|---|
   | `Ω` | 4 | diagonal triple at `(0:1:−1)`, antidiagonal triple at `(0:1:1)` | conjugate: `x = ±i`, `x = ±3i` | node, two rational branches |
   | `Ω₂` | 4 | triple `j = 0` at `(0:0:1)`, triple `i = 1` at `(1:−1:0)` | conjugate: `x = ±i`, `x = ±2√2` | smooth |
   | `Ω₃` | 4 | antidiagonal triple at `(0:1:1)`, pair `(0,0),(1,1)` at `(0:1:−1)` | conjugate: `x = ±i√2`, `x = ±2i` | smooth |

   `Ω: 3m²(D² − 4S²) = 4(S² − D²)²`. The first two elliptic curves are quadratic twists of each other by
   `−1`; the third is `y² = x³ − 4x`. None of the three curves carries a rational seven-square board other
   than the all-equal one. `Ω₂` is the plane image of the two genus-one sections on `7e` found independently
   in `surfaces/quotients/PART4.md` (Theorem 20); `Ω` was reproduced by `search/branch-census`.
2. **Degree 4 is complete for all eight seven-cell configurations (Theorem O5, §4):** up to the board
   symmetries, `(Ω, 7a)`, `(Ω₂, 7e)` and `(Ω₃, 7c)` are the only pairs (plane quartic over `Q` with a rational
   place over `P0`, configuration) with a lift of genus at most one. Of 3,898 pattern orbits, 3,311 are
   excluded by three lemmas (O1, O2, O4), 584 pattern systems are empty by exact standard bases over `Q`,
   and 3 are zero-dimensional and consist of the parametrisations of the three curves. Degrees 2 and 3:
   nothing (154 and 38 systems), in agreement with the conic and cubic censuses.
3. **Where they come from (§6).** For two grid lines through a common cell, the quartics through `P0`
   passing twice through both triple points form a **two-parameter family** with genus-one lifts on the
   five cells of the two lines (lift `z1² = P`, `z2² = Q`; positive rank for many members). Two more kept
   cells impose four conditions. On `7a` the sign changes `S → −S`, `D → −D` cut the family to one
   parameter and the four conditions to one, `(3g − h)(g − 3h) = 0`: this is `Ω`. `Ω₃` is the member
   invariant under `S ↔ D`; `Ω₂` has no symmetry.
4. **The problem, its hypothesis and the count of conditions (§1, §2).** Theorem 3 is re-proved in a
   self-contained way (Theorem O0). The hypothesis "a rational place of the normalisation over `P0`"
   cannot be weakened to incidence: an explicit nodal cubic through `P0` with conjugate branches has class
   2. Every pattern is overdetermined: excess `(d + 4 − s₁ − s₃)/2 ≥ d/2`.
5. **The dual plane (§7).** Dictionary with exact contact orders; conics through `P0` tangent to five cell
   lines do not exist (28 five-sets checked); conics through `P0` tangent to four cell lines are 28 rational
   parabolas, all with lifts of genus 5 on every seven-cell set containing the four cells.

No new magic square with seven square entries was found, and no curve with a lift of genus 0 or of genus 1
and positive rank.

## 1. The statement, and what breaks it

`A` is a set of `k ≥ 4` cells, `X_A = {x_c² = l_c}`, `π: X_A → P²`. No cell line passes through `P0`
(`l_c(P0) = 1`), so `π` is étale over `P0` and the fibre consists of the `2^(k−1)` rational points `(±1 : … : ±1)`.

**Theorem O0 (= Theorem 3 of `seven/marks/PART3.md`, with a self-contained proof).** Let `C` be an integral
plane curve over `Q`, `ν: C~ → C` its normalisation, `K = Q(C)`, and let `P ∈ C~(Q)` be a rational place with
`ν(P) = P0`. Let `Y → C~` be the normalisation of `C~` in the étale `K`-algebra
`L = K[y_c : c ∈ A, c ≠ c₀]/(y_c² − l_c/l_{c₀})` (the normalised lift of `C` to `X_A`). Then:

- (a) `Y` has exactly `2^(k−1)` places over `P`, all of degree one;
- (b) every irreducible component of `Y` over `Q` is geometrically irreducible and contains one of these
  places; so every geometric component of the lift is defined over `Q` and has a rational point over `P`,
  and every relation constant `κ_n` of Proposition C2 (`search/low-degree/REPORT.md`) is trivial;
- (c) if `C` is not one of the eight coincidence lines and a component of `Y` has genus 0, or genus 1 and
  positive rank, then `C` carries infinitely many rational points at which all `k` cells of `A` are
  non-zero squares up to one common factor, the nine entries are pairwise distinct and non-zero, and all
  nine entries are positive.

*Proof.* Let `z` be a uniformiser at `P`; the completion is `K_P = Q((z))`. Each `f_c = l_c/l_{c₀}` is a unit
at `P` with value `1`, hence a square in `Q[[z]]` (binomial series). So `L ⊗_K K_P ≅ K_P^{2^(k−1)}`: (a). A
component of `Y` is a field factor `L_i` of `L`; the place `P` extends to `L_i`, and every extension is one
of the places of (a), of degree one. A function field with a place of degree one embeds in `Q((z))`, in
which `Q` is algebraically closed; so `Q` is algebraically closed in `L_i`: (b). For `κ_n`: evaluate
`∏ f_c^{n_c} = κ_n h²` at `P`. (c) A curve of genus 0 with a rational point is `P¹`; a curve of genus 1 with
a rational point is an elliptic curve. Its rational points map to rational points of `X_A` with finite
fibres over the plane. A geometrically integral curve through `P0` lies in the degenerate locus (17 lines)
only if it is a coincidence line, since no cell line contains `P0`. For positivity: the rational points
are dense in `Y_i(R)` (genus 0), respectively in the identity component of `Y_i(R)` with the point over `P`
as origin (genus 1, positive rank), so infinitely many map into a real neighbourhood of `P0`, where all nine
entries have the sign of `m`. ∎ *Status: written proof, unrefereed.*

A rational place forces `C` to be geometrically integral, and smoothness of `C` at `P0` is not needed.

**What breaks it (the hypothesis is sharp).**

- *Conjugate branches.* Let `F` be the residue field of a place of `C~` over `P0`. The proof gives: every
  `κ_n` becomes a square in `F`. So the classes are trivial if `[F : Q]` is odd, and lie in `{1, δ}` if
  `F = Q(√δ)`. The class `δ` does occur: the cubic `(m : S : D) = (t(t−2)² : t(t²−2) : t²−2)` has a node at `P0`
  with branches `t = ±√2`, and `l_{(0,0)} l_{(1,0)} = 2 (t(t−1)(t−2))²`. So incidence with `P0` is not enough;
  the condition in every system below is a **rational parameter value** at `P0`. *Status: written proof,
  unrefereed; the identity is checked by `dual_checks.py`.*
- *Curves in a cell line:* impossible through `P0`. *Degenerate curves:* only the eight coincidence lines;
  every geometrically integral curve of degree `≥ 2` through `P0` is non-degenerate.

**The search problem.** For a seven-cell configuration `A` and `d ≥ 2`: all integral plane curves `C` over
`Q` of degree `d` with a rational place `P` over `P0` such that (R) `C~` is rational and at most four places
are odd for some kept cell, or (E) `C~` has genus one and no place is odd (Theorem C1 of
`search/low-degree/REPORT.md`, refereed). In case (R), `C~ ≅ P¹` over `Q` and `P` can be put at `t = ∞`:

    m = t^d + …,   deg S < d,   deg D < d,   gcd(m, S, D) = 1,   t ↦ (m : S : D) birational,

unique up to `t ↦ at + b`. Every kept `F_c = m + iS + jD` is then **monic of degree `d`**, `t = ∞` is no odd
place, and the condition is `F_c = H_c q_c²` with `q_c` monic and `H_c` the product of `t − τ_j` over the odd
places `τ_j` of `c` (at most four `τ_j` in all; they may be conjugate). Patterns (the multisets of masks)
are those of `search/branch-census` (Proposition BC2, conditions (P1)–(P3)).

## 2. The count of conditions

Rational curves of degree `d` through `P0` with the place marked depend on `3d − 2` parameters. A kept cell
with `h_c` odd places needs `e_c = (d − h_c)/2` double roots. A place with a mask of size `≥ 2` (*pinned*: the
curve passes through a crossing point) costs one condition, whether the crossing is a double or a triple
point; a place with a single cell costs none. With `s_k` masks of size `k`, `Σ h_c = s₁ + 2s₂ + 3s₃`:

    excess = (number of conditions) − (3d − 2) = (d + 4 − s₁ − s₃) / 2  ≥  d/2 .

Without the point `P0` the excess is one less. So triple points are as cheap as free places, and the least
overdetermined patterns have four masks that are single cells or kept triples. Minimum excess: 1 (`d = 2`),
2 (`d = 3`), 2 (`d = 4`), 3 (`d = 5`), 3 (`d = 6`). `Ω` and `Ω₂` have four triple masks (excess 2); `Ω₃` has two
triples and two pairs (excess 3). The count is heuristic: it assumes independent conditions.
*Status: written proof, unrefereed (elementary).*

## 3. Four lemmas that cut the pattern list

**Lemma O1 (class filter).** Let `C` be as in case (R), with pattern `(e_1, …, e_b)`, and let
`N = {n ⊂ A : |n| even, |n ∩ e_j| even for all j}`. For a pinned mask `e` at the crossing point `p`, of
multiplicity `μ` in the pattern, let `G_p` be the subgroup of `Q*/Q*²` generated by `∏_{c∈n} l_c(p)` for the
`n ∈ N` avoiding the kept cells through `p`. Then `G_p` is trivial if `μ` is odd, `|G_p| ≤ 2` if `μ = 2`, and
`|G_p| ≤ 4` if `μ = 4`.
*Proof.* Galois permutes the places with mask `e`. If `μ` is odd, one orbit has odd length, and Lemma F
(`search/low-degree/PART2.md`, refereed) over its residue field `F`, with `κ_n = 1` (Theorem O0), makes each
generator a square in `F`, hence in `Q`. For `μ = 2` the two places are rational or conjugate over one
quadratic field; for `μ = 4` the kernel of `Q*/Q*² → F*/F*²` has order at most 4. ∎
*Status: written proof, unrefereed.* The lemma uses that `C` is defined over `Q` with a rational place
over `P0`; conjugate odd places are allowed (all three curves found have them). Controls
(`validate_origin.py`): the 23 (coincidence line, configuration) patterns with at most four odd places
pass; all 53 non-degenerate line patterns of the line census are rejected. A control run of the root
formulation on the first 58 patterns of `7a` excluded by O1 found 35 empty over the algebraic closure and
none non-empty; 23 ran over the 30 s limit and are not settled (the lemma does not depend on them).

**Lemma O2 (pure cells of a quartic).** A birationally parametrised rational plane quartic has at most four
lines whose pull-back is the square of a binary quadratic. So a degree-4 pattern has at most four kept
cells outside all masks.
*Proof.* The squares form the projected Veronese surface of degree 4 in `P⁴ = P(binary quartics)`; the
plane spanned by `m, S, D` meets it in at most 4 points unless in a curve. A curve would be a
one-parameter family of lines all meeting `C` with even orders; the general member of such a family is the
general tangent line (one simple tangency, `d − 2` transversal points) or a general line through a fixed
singular point (transversal residual points), a contradiction. ∎ *Status: written proof, unrefereed.* (The
same bound is used in `search/branch-census/census_run.py`.)

**Lemma O3 (degenerate solutions).** Let `d ≤ 5` and let `(m, S, D)` satisfy `F_c = H_c q_c²` for a pattern
with distinct places, the image not contained in a line. Then the map is birational onto a curve of degree
`d` and has no base point.
*Proof.* A common root `z` of `m, S, D` has even multiplicity: otherwise at least four kept cells of the
reduced map vanish at `z` to odd order, and four cell lines are not concurrent. Dividing by the square
leaves a solution of the same pattern in degree `d − 2 ≤ 3` through `P0`. A map of degree `δ ≥ 2` onto its
image `C'` gives a curve `C'` through `P0` of degree `d/δ ≤ 2`; an odd place of `C'` stays odd upstairs unless it
is a critical value of even index, and a map of degree 2 has two critical values, so `C'` has at most
`2 + 4/2 = 4` odd places. No conic or cubic through `P0` has at most four odd places (conic census of
`search/low-degree`, refereed; Theorem BC6 of `search/branch-census`). ∎
*Status: written proof, unrefereed, on top of those censuses.* The lemma is not used in Theorem O5; it
says what a non-empty system means in degree 5. For `d = 6` the same argument leaves the maps
`(t − z)²·(Ω, Ω₂ or Ω₃)`.

**Lemma O4 (Bezout with a line through `P0`).** If all pinned places of a pattern lie over points of one line
`aS + bD = 0` through `P0` and there are at least `d` of them, no curve has the pattern.
*Proof.* `aS + bD` has degree `< d` in `t` and vanishes at `d` distinct places, so it is zero and the image is
the line. ∎ *Status: written proof, unrefereed.*

Counts of pattern orbits (`patterns_origin.json`; `python search/origin/origin_patterns.py`):

| degree | pattern orbits (seven cells) | excluded by O1 | by O2 | by O4 | left for computation |
|---:|---:|---:|---:|---:|---:|
| 2 | 1,378 | 1,224 | 0 | 0 | 154 |
| 3 | 983 | 907 | 0 | 38 | 38 |
| 4 | 3,898 | 2,836 | 352 | 123 | 587 |
| 5 | 1,095 | 1,019 | 0 | 0 | 76 |
| 6 | 4,381 | 3,030 | 0 | 0 | 1,351 |

No pattern with three masks survives O1 in even degree, and none without masks in degree 4.

## 4. The systems and the census

Two independent formulations, both exact over `Q` in Singular 4.4.1.

- **Plane formulation** (`origin_census.py`). Unknowns: the `3d` coefficients of `m, S, D`, the places
  `l, k` beyond `t = 0, 1`, one scalar `u_j` per pinned place (`(m, S, D)(τ_j) = u_j p_j`), one Rabinowitsch
  variable. Equations: divisibility of `F_c` by `H_c`; the monic quotient is a square (`e_c = 1`:
  discriminant; `e_c = 2`: `g₃³ − 4g₂g₃ + 8g₁`, `g₂g₃² − 4g₂² + 2g₁g₃ + 16g₀`). Maps into a line are removed
  exactly: not needed when `P0` and two pinned crossings are not collinear; by the coefficients of
  `aS + bD` when all pinned crossings lie on `aS + bD = 0` (one unit ideal per coefficient); by the `2 × 2`
  minors of `(S, D)` when no place is pinned.
- **Root formulation** (`origin_roots.py`). Unknowns: the places and the coefficients of the monic `q_c`.
  Equations: the coefficients of `Σ r_c F_c` for the four linear relations among the kept cell forms. The
  ideal is weighted homogeneous (no scale fixed); it is saturated by the differences of the places, then
  by the minors.

A unit ideal is the exact statement that the reduced standard basis over `Q` is `{1}`: no solution over the
algebraic closure. A curve with the pattern gives a point of either system: its places are distinct, it
has no base point, and its image is no line. Controls (`validate_origin.py`): three explicit curves through
`P0` built for small cell sets (degrees 4, 5, 6; pair, triple and single masks; `e_c = 1, 2, 3`) are zeros
of the generated equations; the maps of degree 2 and 3 onto the coincidence lines are found and removed.

**Theorem O5 (degree 4).** Let `A` be a seven-cell configuration and `C` a plane quartic over `Q` with a
rational place over `P0` and a lift to `X_A` with a component of genus at most one. Then, up to the eight
board symmetries, `(C, A)` is `(Ω, 7a)`, `(Ω₂, 7e)` or `(Ω₃, 7c)`. In degrees 2 and 3 there is no such curve.
*Proof.* Rational normalisation: every curve has one of the patterns of Proposition BC2
(`search/branch-census`, refereed); Lemmas O1, O2, O4 exclude the patterns counted in the table; each
remaining pattern system is the unit ideal, or is zero-dimensional and all its points are
parametrisations of `Ω`, `Ω₂`, `Ω₃` (§5; the points are counted exactly). Elliptic normalisation (`B = 0`):
the only quartic is `Φ` on `7g` (Theorem Q of `search/low-degree`, refereed; Theorem BC7), and
`Φ(1, 0, 0) = 1`; in degrees 2 and 3 a normalisation of genus one does not occur with `B = 0` (a conic is
rational; an odd degree forces an odd place). ∎
*Status: computer algebra / numerics only (exact standard bases over `Q`), on top of Lemmas O1, O2, O4 and
Theorem O0 (written proofs, unrefereed) and the cited refereed statements.*

| degree | configuration | pattern orbits | O1 | O2 | O4 | system empty over `Q` | of these, by both formulations | non-empty | not settled |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | `7a` | 89 | 77 | 0 | 0 | 12 | 0 | 0 | 0 |
| 2 | `7b` | 283 | 254 | 0 | 0 | 29 | 0 | 0 | 0 |
| 2 | `7c` | 159 | 140 | 0 | 0 | 19 | 0 | 0 | 0 |
| 2 | `7d` | 160 | 141 | 0 | 0 | 19 | 0 | 0 | 0 |
| 2 | `7e` | 286 | 257 | 0 | 0 | 29 | 0 | 0 | 0 |
| 2 | `7f` | 91 | 79 | 0 | 0 | 12 | 0 | 0 | 0 |
| 2 | `7g` | 154 | 137 | 0 | 0 | 17 | 0 | 0 | 0 |
| 2 | `7h` | 156 | 139 | 0 | 0 | 17 | 0 | 0 | 0 |
| 3 | `7a` | 78 | 71 | 0 | 3 | 4 | 0 | 0 | 0 |
| 3 | `7b` | 224 | 210 | 0 | 4 | 10 | 0 | 0 | 0 |
| 3 | `7c` | 119 | 112 | 0 | 4 | 3 | 0 | 0 | 0 |
| 3 | `7d` | 116 | 105 | 0 | 5 | 6 | 0 | 0 | 0 |
| 3 | `7e` | 192 | 179 | 0 | 8 | 5 | 0 | 0 | 0 |
| 3 | `7f` | 60 | 52 | 0 | 6 | 2 | 0 | 0 | 0 |
| 3 | `7g` | 108 | 99 | 0 | 3 | 6 | 0 | 0 | 0 |
| 3 | `7h` | 86 | 79 | 0 | 5 | 2 | 0 | 0 | 0 |
| 4 | `7a` | 273 | 191 | 27 | 12 | 42 | 38 | 1 | 0 |
| 4 | `7b` | 837 | 608 | 69 | 26 | 134 | 0 | 0 | 0 |
| 4 | `7c` | 467 | 347 | 39 | 10 | 70 | 48 | 1 | 0 |
| 4 | `7d` | 452 | 320 | 46 | 18 | 68 | 66 | 0 | 0 |
| 4 | `7e` | 797 | 595 | 66 | 19 | 116 | 0 | 1 | 0 |
| 4 | `7f` | 248 | 161 | 30 | 9 | 48 | 45 | 0 | 0 |
| 4 | `7g` | 423 | 311 | 39 | 17 | 56 | 53 | 0 | 0 |
| 4 | `7h` | 401 | 303 | 36 | 12 | 50 | 45 | 0 | 0 |
| **2** | **all** | 1378 | 1224 | 0 | 0 | 154 | 0 | 0 | 0 |
| **3** | **all** | 983 | 907 | 0 | 38 | 38 | 0 | 0 | 0 |
| **4** | **all** | 3898 | 2836 | 352 | 123 | 584 | 295 | 3 | 0 |

Per-pattern records (verdict, formulation, seconds): `census_origin.json`. Of the 584 empty degree-4
systems, 253 were settled by the plane formulation alone (30 s limit per system), 36 by the root formulation
alone (the plane formulation ran over its limit there, or the run was interrupted), and 295 by both
(cross-check on `7a`, `7c`, `7d`, `7f`, `7g`, `7h`; the two formulations never disagree, and each finds the
three non-empty systems). Total Singular time for the 584 systems: 45 minutes; the largest single system
took 29 s.

## 5. The three quartics

Everything in this section is recomputed by `solutions_d4.py` (sympy and PARI, independent of the census
run); data in `solutions_d4.json`. For each curve the pattern system is zero-dimensional and its points are
exactly the normalised parametrisations of the curve (branches at `P0` × 2 × 2 labelings of the places).
In all three cases the lift has `B = 4`, `r = 2`, and `2^(6−2) = 16` components, each isomorphic over `Q` to
the curve `Y: z1² = P, z2² = Q` of genus 1; the map `(x, z1, z2) ↦ (x², x z1 z2)` onto
`E: y² = X(X + a)(X + b)` (`P = x² + a`, `Q = x² + b`) is multiplication by 2 after an isomorphism `Y ≅ E`. Ranks
are proved 0 by 2-descent (PARI `ellrank`, bounds `[0, 0]`); analytic ranks are 0.

**`Ω` on `7a`** (released `(−1,0)`, `(1,0)`): `(m : S : D) = ((x²+1)(x²+9) : 2x(x²−3) : 4x(x²+3))`,
equation `3m²(D² − 4S²) = 4(S² − D²)²`.

| cell | value | cell | value |
|---|---|---|---|
| `(0,0)` | `(x²+1)(x²+9)` | `(0,±1)` | `(x² ± 2x + 3)²` |
| `(1,1)`, `(−1,−1)` | `(x²+1)(x ± 3)²` | `(−1,1)`, `(1,−1)` | `(x²+9)(x ± 1)²` |

- Three nodes: `P0` with two rational branches (`x = ∞` and `x = 0`, tangent to the coincidence lines
  `D = ±2S`), and the triple points `(0 : 1 : ∓1)` of the two diagonals with conjugate branches
  (`x = ±i`, `x = ±3i`). Invariant under `S → −S` and `D → −D` (`x → −x` gives `(m : −S : −D)`, `x → 3/x`
  gives `(m : −S : D)`).
- Odd places: `x = ±i` (mask: diagonal triple) and `x = ±3i` (mask: antidiagonal triple).
- `E: y² = X(X+1)(X+9)`, minimal model `[0, 1, 0, −24, 36]`, conductor 48, torsion `Z/4 × Z/2`, rank 0. The
  eight rational points of `Y` lie over `x = 0, ∞`: over `P0`. The pattern system has 8 points.

**`Ω₂` on `7e`** (released `(−1,−1)`, `(0,1)`): `(m : S : D) = ((x−2)²(x²+1) : 4(x−3)(x²+1) : 2x(x²−8))`,
equation `16S⁴ + 80S³m + 112S²m² + 48Sm³ − 40DS³ − 176DS²m − 232DSm² − 96Dm³ + 25D²S² + 104D²Sm + 160D²m² = 0`.

| cell | value | cell | value |
|---|---|---|---|
| `(−1,0)` | `(x²+1)(x−4)²` | `(1,±1)` | `(x²−8)(x ± 1)²` |
| `(0,0)` | `(x²+1)(x−2)²` | `(−1,1)` | `(x² − 3x + 4)²` |
| `(1,0)` | `(x²+1)(x²−8)` | `(0,−1)` | `(x² − 3x − 2)²` |

- Smooth at `P0` (`x = ∞`), tangent to the coincidence line `S = 2D`. Passes twice through the triple point
  `(0 : 0 : 1)` of the grid line `j = 0` (`x = ±i`) and twice through the triple point `(1 : −1 : 0)` of the grid
  line `i = 1` (`x = ±2√2`).
- `E₂: y² = X(X+1)(X−8)`, minimal model `[0, −1, 0, −24, −36]`, conductor 24, torsion `Z/2 × Z/2`, rank 0; the
  twist of `E` by `−1`. The four rational points of `Y₂` lie over `x = ∞`. The pattern system has 4 points.
- **The same curve was found independently by the quotients track.** The two sections `R0 − 2G1` and
  `R0 − 2G1 + 2G2` of `surfaces/quotients/PART4.md` (Theorem 20: `7e`, `M = m + S`, pencil 1,
  `T = Q = ((p ± 3)/(3p ± 5))²`) both lie over `Ω₂`: in that normal form
  `P = l_{(−1,0)}/l_{(0,0)} = ((x−4)/(x−2))²` and `Q = l_{(1,−1)}/l_{(1,1)} = ((x−1)/(x+1))²`, and
  `p = (x−4)/(x−2)` gives `q = (p − 3)/(3p − 5)`; `p → −p` exchanges the two sections (checked exactly: both
  parametrised sections satisfy the equation of `Ω₂`). So their plane image has degree 4, their odd places
  are the conjugate pairs `x = ±i`, `x = ±2√2`, and the Jacobian `y² = x³ − x² − 24x − 36` of that report is
  `E₂`.

**`Ω₃` on `7c`** (released `(−1,0)`, `(0,−1)`):
`(m : S : D) = ((x²+2)(x²+4) : −(x²+4) − 2x(x²+2) : −(x²+4) + 2x(x²+2))`, equation
`S⁴ + D⁴ − 2S²D² − 2m(S³ + D³) + 2mSD(S + D) + 9m²(S² + D²) + 14m²SD + 8m³(S + D) = 0`.

| cell | value | cell | value |
|---|---|---|---|
| `(0,0)` | `(x²+2)(x²+4)` | `(−1,1)`, `(1,−1)` | `(x²+2)(x ± 2)²` |
| `(1,1)` | `(x²+4) x²` | `(0,1)`, `(1,0)` | `(x² ± x + 2)²` |
| `(−1,−1)` | `(x²+4)²` | | |

- Smooth at `P0` (`x = ∞`), tangent to the coincidence line `S = −D`; invariant under `S ↔ D` (`x → −x`).
  Passes twice through both diagonal triple points; at `(0 : 1 : −1)` the cells `(0,0)`, `(1,1)` are odd
  and `(−1,−1)` is even (mask: a pair), at `(0 : 1 : 1)` all three antidiagonal cells are odd.
- `E₃: y² = X(X+2)(X+4)`, minimal model `[0, 0, 0, −4, 0]` (`y² = x³ − 4x`), conductor 64, torsion
  `Z/2 × Z/2`, rank 0. The four rational points of `Y₃` lie over `x = ∞`. The pattern system has 4 points.

*Status of §5: computer algebra / numerics only (exact identities; ranks by 2-descent).*

**What the three curves have in common, and what it leaves open** (`lift_curves_23.py`).

- *Shape.* Each passes twice, with a conjugate pair of branches, through two triple points of the kept
  arrangement lying on a common kept cell line (Proposition O6 below); no odd place is rational.
- *Lift.* `Y: z1² = x² + a, z2² = x² + b` is a complete intersection of two diagonal quadrics, the trivial
  2-covering of `E_{a,b}: y² = X(X+a)(X+b)`. So the Jacobian has full rational 2-torsion (torsion
  `Z/2 × Z/2` or `Z/4 × Z/2`), and a rational point of `Y` is a point of `2E(Q)` up to translation.
- *Reduction.* All three have good reduction outside 2 and 3 (conductors 24, 48, 64); `E` and `E₂` have
  the same `j` and differ by the twist `−1`; `E₃` has `j = 1728`. This fits Theorem F of
  `exotic/second/REPORT.md` (negative curves are defined over `Q(ζ₂₄)` or a subfield), but good reduction
  outside `{2, 3}` is an observation here, not a theorem.
- *Does this force rank 0? No.* There are exactly 28 elliptic curves over `Q` with full rational 2-torsion
  and good reduction outside `{2, 3}` (twists by `⟨−1, 2, 3⟩` of the four curves from the unit equation
  `1+1=2`, `1+2=3`, `1+3=4`, `1+8=9`). Of these, 23 have rank 0 and **five have rank 1** (all proved by
  2-descent): `y² = 2X(X+1)(X+3)` (conductor 192), `y² = −3X(X+1)(X+3)` (288), `y² = 6X(X+1)(X−1)`,
  `y² = 6X(X+1)(X+4)`, `y² = −6X(X+1)(X+9)` (576). The three curves found have conductors 24, 48, 64, all
  among the 23 of rank 0. A curve of the same shape with
  `(a, b) ∝ (2, 6), (−3, −9), (6, −6), (6, 24)` or `(−6, −54)` would be a prize curve. In plane degree 4 with
  the seed `P0` none exists (Theorem O5); the degree, the configuration (eight are covered) and the seed
  remain free. (`y² = 6X(X+1)(X+4)` is the curve on which a non-trivial twist of `7h` has positive rank,
  `reviews/campedelli/REPORT.md`.)
- *Tangents.* All three are tangent at `P0` to coincidence lines (`D = ±2S`, `S = 2D`, `S = −D`). *Open.*

*Status: computer algebra / numerics only (ranks by 2-descent in PARI); the completeness of the list of 28
curves rests on the classical solution of the unit equation in 3-smooth integers, not re-proved here.*

## 6. The family behind the three curves

**Proposition O6 (two-line families).** Let `X = {c₀, c₁, c₂}` and `Y = {c₀, c₃, c₄}` be two grid lines
through a cell `c₀`. Let `ℓ₁, …, ℓ₄` be monic linear polynomials and put `F_{c₀} = PQ`, `F_{c₁} = Pℓ₁²`,
`F_{c₂} = Pℓ₂²`, `F_{c₃} = Qℓ₃²`, `F_{c₄} = Qℓ₄²`, where `Q` is forced by the linear relation of `X`
(`2Q = ℓ₁² + ℓ₂²` if `c₀` is the middle cell, `Q = 2ℓ₁² − ℓ₂²` if `c₁` is) and `P` by that of `Y`. This defines
a quartic through `P0` (place `x = ∞`), passing twice through the triple points of `X` and of `Y`, with
`B ≤ 4`, `r ≤ 2` on the five cells of `X ∪ Y` and lift `z1² = P`, `z2² = Q`. After `x → ax + b` the family has two
parameters, which is the count of §2 (excess `−2` on five cells). Every curve with pattern `(X, X, Y, Y)`
arises so. If the mask at the triple point of `X` is only the pair `{c₀, c₁}`, then `F_{c₂} = P²` replaces
`Pℓ₂²` (one parameter less).
*Status: written proof, unrefereed (the identities are the definition; conversely the masks force the
shapes of the `F_c`).*

- `Ω`: the two diagonals, `ℓ₁,₂ = x ∓ 3`, `ℓ₃,₄ = x ± 1`.
- `Ω₂`: the column `j = 0` and the row `i = 1` (`c₀ = (1,0)`, an end of the column and the middle of the
  row), `ℓ₁ = x − 4`, `ℓ₂ = x − 2`, `ℓ₃,₄ = x ∓ 1`: `Q = 2(x−2)² − (x−4)² = x² − 8`, `P = x² + 1`.
- `Ω₃`: the two diagonals with the pair variant: `F_{(1,1)} = P x²`, `F_{(−1,−1)} = P²`, `ℓ₃,₄ = x ± 2`:
  `P = x² + 4`, `2Q = x² + P`.

**The symmetric subfamily for the two diagonals** (`omega_family.py`):

    Ω_{g,h}:  (m : S : D) = ((x²+g²)(x²+h²) : (g−h) x (x² − gh) : (g+h) x (x² + gh)),
    corners (x²+h²)(x ± g)², (x²+g²)(x ± h)²;   lift  z1² = x²+h², z2² = x²+g²;   E_{g,h}: y² = X(X+g²)(X+h²).

- It is invariant under `S → −S`, `D → −D` (`x → −x`, `x → gh/x`), and each member has two rational branches
  at `P0` (`x = 0, ∞`).
- The cell `m + D` is self-reciprocal: `m + D = x² q(x + gh/x)` with `q(y) = y² + (g+h)y + (g−h)²`. So "`m + D`
  is a square" is the single condition `disc q = −(3g − h)(g − 3h) = 0`, and then `m − D` is a square by
  symmetry. **This is why `Ω` exists on `7a`:** the configuration and the pattern are invariant under both
  sign changes, the invariant curves form a one-parameter family, and the two remaining cells impose one
  condition on it. `g = 3h` gives `Ω`.
- On the five diagonal cells `E_{g,h}` often has positive rank: 15 of the 45 curves with
  `1 ≤ h < g ≤ 12` coprime have rank `≥ 1` (proved by `ellrank`), 30 have rank 0; `E_{3,1}` has rank 0. Such
  members give infinitely many boards with the five diagonal entries square: not a seven-square family.
- No other member has `m ± D` or `m ± S` of an admissible shape (square, or `(x²+g²)·□`, `(x²+h²)·□`):
  identities in `g, h` (the three shapes give `g = 3h`, `h = 3g` or degenerate members) and a scan of
  `|g|, h ≤ 12`. For the row and column through the centre the analogous symmetric family
  `m ± S = (x²+h²)(x ± g)²`, `m ± D = (x²+g²)(x ∓ h)²` has no admissible corner except at `g = ±h`, where the
  image is a line.
*Status: computer algebra / numerics only (exact identities; ranks by 2-descent).*

`Ω₃` is the unique member of its one-parameter (pair-variant) family invariant under `S ↔ D`; its cell
`m + D = x⁴ + 2x³ + 5x² + 4x + 4` is again self-reciprocal (`x → 2/x`), and the one remaining condition
holds. `7e` has trivial stabiliser, so `Ω₂` solves four equations in two unknowns without a symmetry.
*Status: open (no explanation).*

**Other configurations and other seeds.** Within plane degree 4 and the seed `P0`, Theorem O5 is the
complete answer: the analogues on the eight configurations are `Ω`, `Ω₂`, `Ω₃`, and `7b`, `7d`, `7f`, `7g`,
`7h` have none. Theorem 3′ of `seven/marks/PART4.md` allows as seed any rational point `s` of the plane, off
the cell lines, at which the kept cells are squares up to one common factor. Proposition O6 carries over
verbatim with leading coefficients `l_c(s)` in place of `1` (the linear relations among the cells hold for
the leading coefficients): again a two-parameter family per seed. The symmetric mechanism behind `Ω` needs
a seed fixed by both sign changes, and `P0` is the only such point off the cell lines; at the seeds on
`S = 0` or `D = 0` (three squares in arithmetic progression, one parameter) the plain count is three
parameters against four conditions, the situation in which `Ω₂` exists at `P0`. Each solution there would
be a new elliptic curve whose rank decides. This is the natural next computation; it was not started.
*Status: open.*

## 7. The dual plane

The line `am + bS + cD = 0` is the point `[a : b : c]` of the dual plane; in the chart `a = 1` the cell line of
`(i, j)` is the **grid point** `(i, j)`, and `P0` is the **line at infinity** `L∞`. The 20 crossing points are
the 20 lines through at least two grid points (8 through three, 12 through two), and the 8 coincidence lines
are their 8 directions (`dual_checks.py`).

**Proposition O7 (dictionary with orders).** Let `β` be a branch of `C` at `p` with tangent line `T`, of type
`(μ, ν)` (local form `(t^μ, t^{μ+ν})`); the dual branch `β*` of `C*` is centred at the point `T*`, has tangent
line `p*` and type `(ν, μ)`. For a grid point `c`:

    ord_β(l_c) = 0        if c is not on the tangent line of β*   (p not on l_c);
               = μ        if c is on that tangent line and is not the centre of β*;
               = μ + ν    if c is the centre of β*                (l_c is the tangent of β).

So a kept cell is odd exactly at the branches of `C*` whose tangent line passes through `c` with `μ` odd, or
which are centred at `c` with `μ + ν` odd, and the orders at one grid point sum to the class `d` of `C*`.
In the ordinary cases: `C` tangent to `l_c` ⟺ `C*` passes through `c`; `C` crosses `l_c` ⟺ a tangent line of
`C*` passes through `c`; a cusp of `C` on `l_c` ⟺ a flex tangent of `C*` through `c`; a flex of `C` along `l_c` ⟺
a cusp of `C*` at `c`; two cells share an odd place ⟺ the line joining the two grid points is tangent to
`C*`. A branch of `C` at `P0` with tangent `T` ⟺ a branch of `C*` centred at the point at infinity `T*` and
tangent to `L∞`: a **parabolic branch**; it meets no grid point, in agreement with `l_c(P0) ≠ 0`. A rational
branch at `P0` ⟺ a rational parabolic branch. Equivalently, with `γ = (m, S, D)` and `γ* = γ × γ'`:
`det(c, γ*, γ*') = F_c · det(γ, γ', γ'')`. *Status: written proof, unrefereed (classical duality of branches).*

**The search problem in the dual plane.** Find the rational curves `C*` of class `d` with a rational parabolic
branch such that, for each of seven of the nine grid points, the tangent lines from that point to `C*` are
all "doubled" (the point lies on `C*`, or the tangent is a flex tangent), with at most four exceptions in
all, an exception shared by two or three grid points being a tangent line of `C*` through them. For a nodal
`C` of degree 4, `C*` is a sextic with 6 cusps and 4 nodes: a cell outside all masks is a node of `C*` at a
grid point, so at most four (Lemma O2 again). The three curves found are of one dual type: `C*` has two
grid lines through a common grid point as double tangents, passes through two further grid points
twice, and its parabolic branch points in the direction of a line joining two grid points (for `Ω`: two
parabolic branches, in the knight directions `(1, ±2)`).

**Conics** (`dual_checks.py`; `dual_parabolas.json`). A conic through `P0` is a parabola in the dual plane, and
tangency to `l_c` is passage through `c`.
- Five tangent cell lines: of the 126 five-sets of grid points, 28 have no three collinear, and none of the
  28 conics through them is a parabola. So no conic through `P0` is tangent to five cell lines, in
  agreement with the conic census.
- Four tangent cell lines: 78 four-sets have no three collinear; through each pass two parabolas over the
  algebraic closure; **28 smooth parabolas are rational**. For each of them and each of the 10 seven-cell
  sets containing the four cells, the lift has `B = 6`, `r = 3`, genus 5 (280 pairs, no exception). These
  are the cheapest curves through `P0` with lifts of genus 2 to 5; their rational points were not searched.
*Status: computer algebra / numerics only (exact).*

## State for resumption

**Superseded by the "State for resumption" of [`PART2.md`](PART2.md)**, which reports on items 1 and 2 below
(degree 5 through `P0`; quartics at other seeds) and gives the current ranked plan. The text below is kept
as the state at the end of the degree-4 round.

**Complete.**
- Theorem O0 with its sharpness example; Lemmas O1–O4; the count of conditions.
- Degrees 2, 3 and 4 for all eight configurations, rational and elliptic normalisation: Theorem O5. Every
  degree-4 pattern system is settled (table of §4: no entry in the last column).
- `Ω`, `Ω₂`, `Ω₃` with their lifts, elliptic curves and ranks; the two-line families; the dual dictionary.
- What the three curves share (§5): the two-line shape with conjugate branches, a lift that is a trivial
  2-covering of an elliptic curve with full rational 2-torsion, good reduction outside 2 and 3. This does
  not force rank 0 (five of the 28 curves of that type have rank 1), so the search is not closed by
  structure: degree, configuration and seed remain free.

**Not started (nothing is half-done; no job is running).** Ranked by expected value:

1. **Two-line families at other seeds** (§6): seeds on `S = 0`, `D = 0` (three squares in progression) and,
   on `7b`, the known board. Per pair of grid lines and pair of extra cells: 4 equations in 3 unknowns
   for the one-parameter seed families. Each solution is an elliptic curve `E_{a,b}` with full 2-torsion
   whose rank decides; with a seed other than `P0` its bad primes are no longer only 2 and 3, and even
   within `{2, 3}` five of the 28 possible curves have rank 1 (§5). Needs the root formulation with leading
   coefficients `l_c(s)` (a small change in `origin_roots.py`: `F_c = l_c(s)·H_c·q_c²`).
2. **Degree 5** (76 pattern systems, all with `e_c ≤ 2`, excess `≥ 3`): `origin_census.py --degree 5`, then
   `origin_roots.py --degree 5 --only-open RAW`. Minutes.
3. **Degree 6** (1,351 pattern systems; `e_c = 3` is implemented in both formulations; `b = 0` uses the chart
   described in `origin_roots.py`). Start with the patterns with two crossings each visited twice (the
   shape of the three curves): there the two-line construction gives explicit families with more
   parameters. Expect the positive-dimensional components `(t − z)²·Ω`, `(t − z)²·Ω₂`, `(t − z)²·Ω₃`
   (Lemma O3). The root formulation is the faster one on these shapes.
4. **Elliptic normalisation with `B = 0`, degree 6**: add `F(1, 0, 0) = 0` to the case S3 systems of
   `search/low-degree/PART2.md` (Lemma S); case S2 is open there.
5. **Lifts of genus 2 to 5 through `P0`:** (i) the 28 parabolas of §7: on each, three monic quadratics
   `F₁, F₂, F₃` must be squares; the quotients `y² = F_iF_j` are elliptic curves with a rational point at
   infinity; rank 0 for one of them settles the conic; (ii) lines through `P0` in direction `(a : b)`: the
   quotients `y² = ∏_{k∈T} (x + c_k)`, `c_k = ia + jb`, over the 4-subsets `T` of kept cells have full 2-torsion;
   one of rank 0 excludes every seven-square board with `S : D = a : b` (after checking its torsion points).
   A sieve over all primitive `(a, b)` up to a height bound is a finite exact computation (the known board
   has `S : D = −247 : 825`).
6. Cross-checks owed: the `--origin` option of `search/branch-census/census_run.py` must reproduce `Ω` on
   `7a`, `Ω₂` on `7e`, `Ω₃` on `7c`; it solves all patterns over the algebraic closure, so it may also find
   quartics through `P0` that Lemma O1 excludes (not defined over `Q`, or without a rational branch). A
   referee for O0–O7 and Theorem O5.

**How to rerun.** See "Reproduction". The raw per-system records of the runs are not in the repository;
`census_origin.json` holds the verdict, formulation and seconds per pattern, and the runs are resumable
(one JSON line per system; `--retry` reruns time-outs). The degree-4 run was done in batches of at most
20 minutes: plane formulation with a 30 s limit per system, then the root formulation with a 150 s limit
on the systems left open; no system needed more.

## Statements for Lean

Elementary or finite (statements with `ring` proofs in [`Origin.lean.draft`](Origin.lean.draft), not built):

1. `omega_cells`, `omega_equation`; `omega2_cells`; `omega3_cells`: the cell identities of §5.
2. `two_line_family`, `two_line_family_square`, `two_line_family_disc`: the identities of `Ω_{g,h}`,
   `m + D = x² q(x + gh/x)`, `disc q = −(3g − h)(g − 3h)`.
3. `node_class_two`: `t(t−2)² · (t(t−2)² + t(t²−2)) = 2 (t(t−1)(t−2))²`.
4. Lemma O4 as "a polynomial of degree `< d` with `d` distinct roots is zero" (Mathlib).
5. Finite: the 28 five-sets with no three collinear and their conics (no parabola); the counts of §3.

Not elementary (named hypotheses if formalised): rank 0 of the three elliptic curves; Theorem O0 (needs
completions of function fields); the unit ideals (certificates could be exported as cofactors).

## Next

As in "State for resumption", items 1 to 5 in that order; item 1 is the one aimed directly at a positive
rank.

## Reproduction

From the repository root; `SINGULAR` = path of the Singular 4.4.1 executable; `python` = the repository's
environment (sympy, cypari2). All exact. Times are single-threaded.

| command | what | time |
|---|---|---|
| `python search/origin/origin_patterns.py` | pattern orbits and the lemmas O1, O2, O4; `patterns_origin.json` | 10 s |
| `python search/origin/validate_origin.py` | controls for O1 and for the generated equations | 5 s |
| `python search/origin/origin_census.py --degree 2 --out RAW` (also `3`) | plane formulation, degrees 2 and 3 | 20 s |
| `python search/origin/origin_census.py --degree 4 --out RAW --timeout 30` | plane formulation, degree 4 | about 40 min |
| `python search/origin/origin_roots.py --degree 4 --out RAW --only-open RAW --timeout 150` | root formulation on the systems left open | about 15 min |
| `python search/origin/origin_roots.py --degree 4 --out RAW2` | root formulation on every system (cross-check) | about 1 h |
| `python search/origin/summarize.py RAW RAW2` | the table of §4 and `census_origin.json` | 10 s |
| `python search/origin/solutions_d4.py` | §5; `solutions_d4.json` | 10 s |
| `python search/origin/lift_curves_23.py` | §5, the 28 possible lift curves; `lift_curves_23.json` | 5 s |
| `python search/origin/omega_family.py` | §6; `omega_family.json` | 1 min |
| `python search/origin/dual_checks.py` | §1 example, §7; `dual_parabolas.json` | 5 s |

`origin_census.py` and `origin_roots.py` take `--configs`, `--patterns a:b` and `--deadline SECONDS` for
resumable batches; `origin_roots.py --only-excluded O1` solves the patterns excluded by a lemma (control).
They import `arrangement.py` and `patterns.py` from `search/branch-census/`.
