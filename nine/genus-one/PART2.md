# Curves of genus one on the nine-square surface: second chunk

Track `nine-genus1`, 3 December 2026. Written by an AI agent; nothing here has been read by a person. Notation,
conventions and the engine are those of `REPORT.md` (called Part 1). Status labels as there; "computed" means
`computer algebra / numerics only` with the script named.

## 0. Outcome

1. **Dual-plane pencils as a source of differentials (task 1): the construction is now systematic, and it gives
   nothing beyond `ω₃` and `ω₄`.** A differential whose numerator has degree 1 in the point is exactly the Legendre
   transform of a foliation of the dual plane (2.2); pencils of curves are the foliations with a rational first
   integral. A scan of *all* foliations of degree `m ≤ 14` with weights invariant under the dihedral group (and of
   degree `m ≤ 8` for weights invariant under each of three subgroups of order 2 or 4) finds, with twist `≤ 0`, only
   `ω₃` (`m = 3`) and `ω₄` (`m = 4`) (computed, modulo `p`; zeros are proofs). `ω₃` is the Legendre transform of the
   Fermat field `Σ c_i³ ∂/∂c_i`, whose 13 singular points are the points with coordinates in `{0, ±1}`: the nine
   grid points and the four points dual to the lines `x₁ = 0`, `x₂ = 0`, `x₁ = ±x₂`. That is why its web has exactly
   13 integral lines. So no pencil produces a differential with zeros over the type B points and poles over
   type A; the half-space `m_B > m_A` is not reached this way.
2. **But the six-dimensional space of quartic differentials off the nodes contains such forms** (section 4,
   computed; the explicit forms are verified symbolically). It contains a form `β₁` vanishing to order 2 along
   the exceptional curves over the triple point `(0:1:−1)` (type B) with poles of order 2 over types A and O, its
   mirror image `β₂` for `(0:1:1)`, and four more forms with zeros over one type A point or two type O points.
   By Proposition 3.3 of Part 1 each gives a linear inequality on the multiplicity vector of every curve of genus
   ≤ 1 that is not a leaf of its web (Theorem 4.2), among them

       m_{(0:1:−1)} ≤ m_A + m_O      and      m_{(0:1:1)} ≤ m_A + m_O .

   Together with Theorem 7.7 (`m_A ≤ m_B`) this bounds the type B multiplicities from both sides, but only
   outside the leaves of the two new webs, which are not classified (they are not Legendre transforms).
3. **Two further explicit forms with invariant weights** (2.4): the quartic `σ₄`, the one combination of `ω₄` and
   `z₀₀τ` with *no* pole on the centre line; its poles lie only over the four type O triple points, and it lives
   on the eight-square surface that releases the centre. And a new sextic `ρ₆` in the character of `ω₃`. On a
   curve of genus 1 whose plane image misses the four type O triple points, `ω₄` and `z₀₀τ` (hence `σ₄`) restrict
   to constant multiples of `dz⁴`.
4. **Resultant route for `τ` (task 2): done, and it proves more than asked** (Theorem 3.1). *There is no curve
   of geometric genus 1 on `W` whose plane image misses the two type B triple points and has `2·m_O < d`.* In
   particular **every curve of genus 1 on `W` meets the exceptional curves** (statement G1-E of Carlson's
   repository), now without Miyaoka's inequality and without Magma: the dual curve of the plane image would lie in
   an explicit plane curve of degree 178, whose two non-linear factors (degrees 8 and 44) are not duals of leaves
   of the web of `τ`. The pairs `(6, 2)` and `(7, 3)` are removed only for multiplicity vectors with `m_B = 0`.
5. **Pole vectors (task 3):** the orders along the exceptional curves are now computed triple point by triple
   point for every section off the nodes in degrees 4, 5, 6 (twist 0) and 7, 8 (twist `−h`):
   `data/polevec_m*_n*.json`. Fed into the table of survivors of Miyaoka's inequalities (2167 pairs `(d, S1)` with
   `d ≥ 6`), with Bezout on the nine cell lines and on `x₁ = 0`, `x₂ = 0`: 2158 pairs remain; with all explicit
   differentials: 2155 (section 5). (The counts 226 and 69 of sections off the nodes in degrees 6 and 8 are
   dimensions modulo `p`, i.e. upper bounds, until a lower bound over `ℚ` is reconstructed.) The differentials of degree `≤ 8` remove almost nothing from the *table*,
   because its entries are realised by nearly equidistributed multiplicity vectors; what they do is cut the
   *multiplicity space* by the inequalities of item 2. The scans of degree 9 (twists `−h`, `−2h`) and of degree
   10 (twist `−h`) were run on the second machine: 559 sections off the nodes at `(9, −h)`, **none** at `(9, −2h)`
   (a proof), 3703 at `(10, −h)`; in none of the three is there a section with poles of order `≤ 2` over all triple
   points, and the table does not move (section 5.3).
6. **Quotients (task 4):** the projections to the 36 seven-square surfaces give no numerical condition on
   `(d, m_P)` by themselves (the image of a curve of genus 1 has genus ≤ 1 automatically); what transfers is
   (i) differentials of the quotient, which pull back to forms with poles only over the triple points that
   survive in the quotient, and (ii) the product-quotient structure of the hourglass, which would finish the
   classification on `V` once the curves of genus ≤ 1 on the hourglass surface are listed (section 6).
7. **Agreement with the referees.** The proof of Proposition 3.3 in Part 1 was repaired as the referee asked
   (statement unchanged). The local normal forms of Part 1 agree with the second referee of Carlson's theorem:
   the plane tensor `η₄` has a simple pole on each of the nine cell lines, the centre line included (section 1).

## 1. Checks requested by the orchestrator

**1.1 Proposition 3.3.** With `n` the degree of `C → Γ`: `2·C·h = n·d` and `2·Σ_{x over P} C·E_x = n·m_P`, so the
degree of the bundle on the normalisation is `m(2g − 2) + (n/2)(Σ p_P m_P − j d)`. This replaces the factors
`128/N'` of the first version, which were wrong by a factor 2 for curves over cell lines. Test: a curve of genus 1
over the centre line has `n = 8`, `d = 1`, `m_P = 1` at four triple points, hence `C·h = 4` and 16 crossings of
exceptional curves, as counted directly. Theorems 7.2, 7.3 and 7.7 use only the statement. For `ω₃` on such a
curve `Σ p_P m_P = −2 + 2 = 0`: the restriction is zero or has no zero, no contradiction.

**1.2 Simple pole on the centre line.** Modulo `x·w`, Carlson's numerator is `Ñ ≡ x₀·N₁` with

    N₁ = x₀ (w₀² − w₂²)(w₀² − 3w₁²) − 2 x₁ w₀ w₁ (w₁² − w₂²)

(both restrict to `F₄ = 2apu(p²−1) + (u²−1)(u²−3p²)` on the tangent line `b = pa − u` in the chart `x₀ = 1`;
`scripts/omega3_web.py` checks the restriction of `Ñ`). So `η₄ = N₁/∏_c ℓ_c` with a simple pole on all nine lines.
In the output of `scripts/omega4_local.py` (Part 1, section 11) this is the line
`line (0, 0) orders [0, -, 2, 1, 4]`: upstairs orders `2o + k − 4` of the coefficients of `dw^k ds^{4−k}`, i.e.
plane orders `o − 2 = 0, –, 0, −1, 0` for `k = 0, .., 4`: the only pole is a simple one, on `df³ ds`. I agree with
the corrected section 10.2 of `carlson/REPORT.md`: on the 16 curves over the centre line the restriction of `ω₄`
is the non-zero tensor `ds⁴/(s²(s²−1)²)`, and a transversal crossing of the centre line by another curve is
excluded exactly as for the other eight lines (Part 1, section 8, item 2).

**1.3 Credit for `ω₃`.** The novelty audit (`literature/NOVELTY.md`, item 7) found `ω₃`, its 3-web and the first
integral `(u² − 1)p²/(u²(p² − 1))` in Carlson's public repository
(`experiments/research-pairing/round16_moonshot/moonshot_m3_bombieri_lang/MOONSHOT_M3.md`, sections 10.4 and 10.6),
used there for rational curves only. Section 7.5 of Part 1 re-derived them without knowing this; the credit for
the form, the web and the first integral belongs to that file. What Part 1 adds is the order of `ω₃` along the
exceptional curves (zeros over type A), the leaves as images of conics under the cubing map, Lemma 7.6 and the
half-space theorem 7.7 for genus 1; the twisted quartic `τ` was not found anywhere.

## 2. Numerators of low degree in the point (task 1)

**2.1 Weights.** Write a form as `ω = P(x; x×dx)·∏_c z_c^{−a_c}` with `P` of bidegree `(q, m)` modulo `x·w` and
integers `a_c` (the *weights*; `a_c = 2e_c − [c ∈ T]` in the notation of Part 1). It is a section of
`S^mΩ(n h)` with `n = 2q + 4m − Σ_c a_c`. Conditions (L), (N) of Part 1 read:

- (L) the coefficient of `df^k ds^{m−k}` of `P` vanishes along `L_c` to order `≥ ⌈(a_c − k)/2⌉`;
- (N) `ω` has order `≥ μ` along the exceptional curves over the triple point of the grid line `g` iff the part of
  degree `D` of the local numerator is divisible by `(A dB − B dA)^{a_g − m − 2D + μ}`, `a_g = Σ_{c∈g} a_c`.

`q` is the number of moving points of tangency of the web on a general line (after removing cell-line factors).
`scripts/lowq.py` enumerates, for given `(q, m)`, all weight patterns invariant under a group with a non-zero
solution space and `n ≤ 0`, by intersecting the nested subspaces "order `≥ a` at the cell `c`"; unknowns: at most
273. It recovers `ω₃`, `ω₄` and `τ` with their orders along `E` (validation).

**2.2 `q = 0` and `q = 1`** (`written proof, unrefereed`).

- `q = 0`: `P = Q(w)`. The web consists of the lines belonging to the curve `Q = 0` of the dual plane (an
  algebraic web). (L) with weight `a` at `c` says that `Q` has multiplicity `≥ a` at the grid point `c`. The
  twist is `4m − Σ a_c ≥ m > 0`, since a curve of degree `m` has `Σ a_c ≤ 3m` at the nine base points of the
  cubic pencil. Example: `θ_g` of Part 1 (`Q` = the line through the three points of `g`). Its order along `E` is
  `+1` over its own triple point and `1 − |g ∩ g'|` over the triple point of another grid line `g'`.
- `q = 1`: `P = x·v(w)` for a homogeneous vector field `v` of degree `m` on the dual plane, unique modulo the
  radial field; the web `x·v(x×dx) = 0` is the Legendre transform of the foliation `F_v` (the leaves of the web
  are the dual curves of the leaves of `F_v`): a line `w` through `x` is a web direction iff the tangent line
  of `F_v` at `w` is the line dual to `x`, i.e. iff `x·v(w) = 0`. The dimension `(m+1)(m+3)` is that of the space
  of foliations of degree `m`. (L) with `a_c ≥ 1` says that `c` is a singular point of `F_v`; with `a_c = 2`, that
  the linear part there is radial. A pencil `F = λG` of degree `e` gives `v = ∇F × ∇G` divided by its common
  factor.
- `ω₄`: `v = ∇F × ∇G` for the pencil of cubics through the nine grid points (Carlson), `x·v = N₁`, weights 2
  everywhere.
- `ω₃`: `v = (w₀³, w₁³, w₂³)`, weights 2 at the centre and at `(±1,±1)`, 1 at `(±1,0), (0,±1)`. The flow of `v` is
  `d(c_i^{−2})/dt = −2`, so the differences `c_i^{−2} − c_j^{−2}` are first integrals: this is `κ₃` of Part 1.
  Singular points of `F_v`: `c_i³ = λc_i` for all `i`, i.e. the 13 points with coordinates in `{0, ±1}`: the nine
  grid points and `(0:1:0)`, `(0:0:1)`, `(0:1:±1)`, the lines `x₁ = 0`, `x₂ = 0`, `x₁ = ±x₂`. These are the 13
  integral lines of the web (Part 1, 7.5). The numerator is invariant under all permutations and sign changes
  of the coordinates; only the denominator singles out `x₀`.

**2.3 Result of the scan** (computed, modulo `p = 524287`; `data/lowq_q*_m*_*.json`).

| `q` | weights invariant under | `m` | patterns with twist `≤ 0` |
|---|---|---|---|
| 0 | `D₄` (twist `≤ 2`) | 2..6 | only `m = 2`, twist `+2`: `θθ'` for the two axes, and for the two diagonals |
| 1 | `D₄` | 2..14 | `ω₃` (`m = 3`), `ω₄` (`m = 4`), nothing else |
| 1 | Klein group of axis reflections | 2..8 | the same two |
| 1 | `⟨(i,j) ↦ (j,i)⟩` | 2..8 | the same two |
| 1 | `⟨(i,j) ↦ (−i,j)⟩` | 2..8 | the same two |
| 2 | `D₄` | 2..10 | `x₀ω₃`, `x₀ω₄`, `ω₃²` (6), `ω₃ω₄` (7), `ω₄²` (8) |
| 3 | `D₄` | 2..8 | multiples of the above by `x₀` |
| 4 | `D₄` | 2..7 | the above, `σ₄` (`m = 4`; a combination of `ω₄` and `z₀₀τ`, see 2.4), and a new form `ρ₆` (`m = 6`) |
| 5 | `D₄` | 3..6 | the above, `τ` (`m = 4`, twist `−1`), multiples by cell forms |

("`x₀ω`" means the same differential with numerator multiplied by `x₀` and weight at the centre raised by 2.)

**Conclusion for task 1** (computed). In the range scanned, the only differentials over `V` minus the nodes with
twist `≤ 0` that are Legendre transforms of foliations of the dual plane, in particular the only ones coming from
pencils of curves there, are `ω₃` and `ω₄`. Pencils of curves of degree `e` give foliations of degree at most
`2e − 2`, so this covers all pencils of degree `e ≤ 8` with weights invariant under `D₄` and `e ≤ 5` for the three
subgroups. No such form has zeros over the type B points.

**2.4 The forms `σ₄` and `ρ₆`** (computed; exact numerators in `data/lowq_forms.json`, (L) and (N) verified
symbolically by `scripts/lowq_forms.py`).

- `σ₄ = P_σ(x; w) / (∏_{(±1,0),(0,±1)} ℓ_c · ∏_{(±1,±1)} ℓ_c²)`, `P_σ` of bidegree `(4, 4)`, 35 monomials; trivial
  character, twist 0, weights `(0, 2, 4)` at (centre, the four cells `(±1,0),(0,±1)`, the four cells `(±1,±1)`).
  It has **no pole on the centre line**, order exactly 0 along the exceptional curves over the four triple
  points of types A and B and order `−2` over type O. It is not independent of the forms of Part 1:
  `σ₄ = c·(λ ω₄ + z₀₀τ)` for constants `c, λ` (with the normalisations of the scripts, `σ₄ ∝ ω₄ + z₀₀τ`; checked on tangent lines by
  `scripts/g1e_resultant.py`), the unique combination in which the simple poles of
  `ω₄` and `z₀₀τ` on the centre line cancel. So it is the pull-back of a quartic differential on the eight-square
  surface that releases the centre, regular off its 64 nodes. On the tangent line its restriction is irreducible
  of degree 4 in `a`, with top part `b⁴(p² − u²)²`.
- `ρ₆`: `m = 6`, `q = 4`, 42 monomials, weights `(4, 3, 4)`, character `{(±1,0),(0,±1)}`, twist 0, orders exactly
  `0, −2, −1` over types A, B, O. New (it is not a product of forms of lower degree: there is no cubic in the
  trivial character).

**Consequence** (`written proof, unrefereed`, given the orders). Let `C` be a curve of genus 1 on `W` whose plane
image misses the four triple points of type O (`m_O = 0`; the 16 known curves are of this kind). Then `ω₄` and
`z₀₀τ` restrict to `C` as constant multiples of `dz⁴`, and the second constant is 0 as soon as `m_A + m_B < d`
(Theorem 7.2). The space of quartics in the trivial character with poles only over type O is spanned by these
two, so no third constant is available in degree 4.

## 3. The resultant route for `τ` (task 2)

Chart `x₀ = 1`, `(a, b) = (x₁, x₂)`. A point of the projectivised tangent bundle is `(a, p, u)`: the point
`(a, b = ap − u)` with tangent line `b = pa − u`. Along the lift `Γ'` of a curve `Γ` that is not a line,
`du = a dp`, and `(p, u)` runs through the dual curve `Γ^∨`. On a tangent line, `τ` restricts to
`(a² − 1)(b² − 1)·G(a, p, u)` with `G` of degree 5 in `a` (Part 1, 7.1), `ω₃` to `M₃ = ap(1 − p²) + u(u² − 1)` and
`ω₄` to `F₄ = 2apu(p² − 1) + (u² − 1)(u² − 3p²)`, up to the cell forms in the denominators.

**Lemma 3.0** (`written proof, unrefereed`). Over an integral curve of the web of `ω₄` of geometric genus 1 (the
dual `K^∨` of a smooth cubic `K` of Carlson's pencil) every component of the preimage in `W` has genus `> 1`. So a
curve of genus 1 on `W` on which `ω₄` vanishes lies over the centre line.

*Proof* (corrected after the referee report `reviews/hourglass-curves/REPORT.md`, part B, defect 6: the first
version claimed four ramification points different from `c`). The normalisation of `K^∨` is `K` (Gauss map). Let
`c` be a grid point; it lies on `K`. Projection from `c` is a double cover `K → ℙ¹` with four distinct
ramification points. One of them is `c` itself exactly when `c` is a flex of `K` (the grid centre is a flex of the
smooth members of the pencil); so at least three ramification points `q` differ from `c`. None of these is a flex
(a flex tangent meets `K` nowhere else, and the tangent at `q` passes through `c ≠ q`). At such `q` the dual curve
has a smooth branch at the point `T_qK` whose tangent is the line dual to `q`, different from `L_c`; so `ℓ_c`
vanishes there to order exactly 1 and the cover of `K` is ramified.
A ramified cover of a curve of genus 1 has genus `> 1`. The rational leaves are Carlson's 15 lines and 2 conics,
over which the genus is 1 only for the centre line (his Proposition 6.2). ∎

**Theorem 3.1** (`written proof, unrefereed`; the resultant and its factorisation are exact computer algebra:
`scripts/g1e_resultant.py A`, 35 s). Let `C ⊂ W` be an irreducible curve of geometric genus 1 with plane image
`Γ` of degree `d`. Then

    m_B ≥ 1     or     2·m_O ≥ d .

In particular `C` meets the exceptional locus (take `m_A = m_B = m_O = 0`).

*Proof.* Suppose `m_B = 0` and `2m_O < d`. By Theorem 7.7, `m_A = 0`. `Γ` is not a line: by the line census
(`surfaces/invariants/REPORT.md`, refereed) the only line carrying curves of genus 1 is the centre line, which
has `m_B = 2`. (i) `m_A + m_B + 2m_O < d`, so `τ` vanishes on `C` (Theorem 7.2): `G = 0` on `Γ'`. (ii) `ω₃` has its
poles over type B and its zeros over type A, so it is regular on a neighbourhood of `C` and restricts to
`c₃·dz³`; `c₃ ≠ 0`, since otherwise `Γ` would be a leaf of the web of `ω₃` (Part 1, 7.5–7.7: impossible for genus
1 unless over the centre line). (iii) `ω₄` restricts to `c₄·dz⁴` with `c₄ ≠ 0` (Lemma 3.0). So

    Φ = ω₃⁴/ω₄³ = M₃⁴ · (1 − a²)(1 − b²) / ( F₄³ · (1 − (a+b)²)(1 − (a−b)²) )

is a non-zero constant on `Γ'`. The vector field

    X = −(G_p + a G_u) ∂_a + G_a (∂_p + a ∂_u)

satisfies `X(G) = 0` and `X(u) − aX(p) = 0`: it is tangent to the surface `{G = 0}` and to the contact planes, hence
to the lift of every leaf of the web of `τ`, in particular to `Γ'`. So `H := X(log Φ)·M₃F₄·`(cell forms), a
polynomial of degree 15 in `a`, vanishes on `Γ'`, and `Γ^∨` lies in the plane curve

    R(p, u) = Res_a(G, H) = 0 .

Computed: `R ≠ 0` has degree 178 and factors over `ℚ` into 16 linear forms (with multiplicities 1 to 21: the
lines `p = 0, ±1`, `u = 0, ±1`, `u = ±p`, `u = ±p ± 2`, `u = ±2p ± 1`), one factor of degree 8 and one of degree 44.
A line of the dual plane is not the dual of a curve. For the two other factors `r` the script substitutes the
point of tangency `a = −r_p/r_u` of the dual curve into `G` and finds `G ≢ 0` modulo `r`: their duals are not
integral curves of the web of `τ`. Contradiction. ∎

Remarks. (1) The linear factors are pencils of lines through the points where the argument degenerates: triple
and double points of the arrangement and points at infinity. (2) The first attempt used `σ₄/ω₄` instead of `Φ`;
there the resultant vanishes identically, because `σ₄` is a combination of `ω₄` and `z₀₀τ` (2.4). (3) The proof
uses `ω₃` only through `m_B = 0`. For curves through type B points `Φ` acquires poles and the argument stops.
(4) What is used from elsewhere: Theorem 7.2, 7.7 and Lemma 7.6 of Part 1, Carlson's classification of the
rational leaves and his genus table, and the line census.

## 4. Orders along the exceptional curves, triple point by triple point (task 3, first half)

`scripts/polevec.py M N` computes, for every character with a non-zero space of sections off the nodes, the
maximal order vectors: vectors `o ∈ ℤ⁸` such that some non-zero section has order `≥ o_P` over every triple point
`P` and no entry can be raised. Modulo `p`. Data: `data/polevec_m{4,5,6}_n0.json`, `polevec_m7_n-1.json`,
`polevec_m8_n-1.json`. Names of the triple points: `A1 = (0:1:0)`, `A2 = (0:0:1)`, `B1 = (0:1:−1)`, `B2 = (0:1:1)`,
`O1 = (1:1:0)`, `O2 = (1:−1:0)`, `O3 = (1:0:1)`, `O4 = (1:0:−1)`. (`A1, O1, O2` lie on the line `x₂ = 0`;
`A2, O3, O4` on `x₁ = 0`.)

**4.1 Degree 4, trivial character** (six-dimensional). The maximal order vectors are those of `ω₄` (all 0) and

| form | zeros (order 2) | poles (order 2) | order 0 |
|---|---|---|---|
| `β₁` | `B1` | `A1, A2, O1, O2, O3, O4` | `B2` |
| `β₂` | `B2` | `A1, A2, O1, O2, O3, O4` | `B1` |
| `α₁` | `A1` | `B1, B2, O3, O4` | `A2, O1, O2` |
| `α₂` | `A2` | `B1, B2, O1, O2` | `A1, O3, O4` |
| `ο₁₂` | `O1, O2` | `B1, B2, O3, O4` | `A1, A2` |
| `ο₃₄` | `O3, O4` | `B1, B2, O1, O2` | `A1, A2` |

each realised by a one-dimensional space. `scripts/h4_forms.py` reconstructs `β₁`, `α₁`, `ο₁₂` over `ℚ` (numerators
of bidegree `(10, 4)` with 187, 75, 83 standard monomials; `data/h4_forms.json`) and verifies (L) and the orders
above symbolically; the other three are their mirror images. On a tangent line the numerator of `β₁` is
irreducible of degree 10 in the point; those of `α₁` and `ο₁₂` are `(a² − 1)(b² − 1)` times an irreducible factor
of degree 6. The six forms and `ω₄` span the space (seven vectors, one relation); `z₀₀τ` and `σ₄` lie in it with
order vector `(0, 0, −2)` by type, dominated by that of `ω₄`.

**Theorem 4.2** (`written proof, unrefereed`, given the orders, which are verified symbolically for the explicit
numerators). Let `C` be a curve of geometric genus 1 on `W` with plane image `Γ` (not a cell line). Then each of
the following holds, unless `Γ` is an integral curve of the plane 4-web of the form named:

    (β₁)   m_{B1} ≤ m_A + m_O                 (β₂)   m_{B2} ≤ m_A + m_O
    (α₁)   m_{A1} ≤ m_B + m_{O3} + m_{O4}     (α₂)   m_{A2} ≤ m_B + m_{O1} + m_{O2}
    (ο₁₂)  m_{O1} + m_{O2} ≤ m_B + m_{O3} + m_{O4}        (ο₃₄)  m_{O3} + m_{O4} ≤ m_B + m_{O1} + m_{O2}

*Proof.* Proposition 3.3 with `j = 0` and `p_P = −`order. ∎

(α₁) and (α₂) are implied by Theorem 7.7 (`m_{A1} ≤ m_A ≤ m_B`); the other four are new. A curve violating two
of these inequalities lies over a common leaf of two webs, hence in an explicit resultant locus; a curve
violating one lies over a leaf of one web. The leaves of these six webs are not classified; their
numerators are not of Legendre type (2.3), so there is no first integral on the dual plane to use.

**4.3 Other characters and degrees.**

- Degree 4, the other ten forms (`z_cτ` and the two of the orbit `{(−1,−1),(1,1)}`): no zeros along `E`; the two of
  that orbit have poles only over one type B point (order 2) and the four type O points (order 1).
- Degree 5 (twelve forms): no zeros along `E`.
- Degree 6, twist 0 (226 sections): 162 maximal order vectors, among them forms vanishing to order 2 over a single
  triple point of any type with poles of order 2 or 3 elsewhere, `ω₃²` (order `+2` over both type A points, `−2`
  over type B, 0 over type O), and in the character of `ω₃` forms with order `+2` over one type A point. None
  gives a half-space not implied by Theorem 4.2 and Theorem 7.7 in the symmetric relaxation of section 5.
- Degree 7, twist `−h`: `τω₃`, orders `0, −2, −2` over types A, B, O.
- Degree 8, twist `−h` (69 sections): 30 maximal order vectors; none has all orders `≥ −1`; the sums of pole
  orders over the types (A, B, O) that are minimal are `(2, 2, 8)` (`ω₄τ`), `(0, 6, 12)`, `(4, 6, 7)`, `(6, 0, 16)`.
- Degree 9, twist `−h` (559 sections in 34 character orbits, spaces of dimension at most 8): 284 maximal order
  vectors (`data/polevec_m9_n-1.json`), one of them with a zero over a triple point; the minimal pole sums are
  `(1,8,14)`, `(2,4,14)`, `(2,6,12)`, `(2,8,10)`, `(3,6,11)`, `(4,3,16)`, `(4,5,12)`, `(4,7,10)`, `(5,8,9)`, `(6,6,10)`:
  all have total at least 20, against 12 for `τ`.
- Degree 9, twist `−2h`: no section off the nodes in any character (computed modulo `p`, hence a proof).
- Degree 10, twist `−h`: 3703 sections off the nodes (all 51 orbits carry some, dimension at most 30); 2224 with
  poles `≤ 4` on all of `E`, 251 with poles `≤ 3`, none with poles `≤ 2`. Orders by triple point not computed.

## 5. The table of survivors (task 3, second half)

**5.1 Method** (`scripts/kill_table.py`, exact rational arithmetic; `scripts/collect_forms.py` gathers the
inequalities from the order vectors). For a pair `(d, S1)` consider all real vectors `m ≥ 0` with sum `S1`
satisfying: Bezout on the nine cell lines and on `x₁ = 0`, `x₂ = 0`; `m_A ≤ m_B`; and, for every differential,
`Σ p_P m_P ≥ j·d`. All conditions are convex and the set of differentials is stable under `D₄`, so if an integer
vector satisfies them, so does its average over `D₄`, which has the shape `(α, α, β, β, γ, γ, γ, γ)` and no larger
`S2`. The script minimises `S2 = 2α² + 2β² + 4γ²` exactly over the resulting polygon and tests the three Miyaoka
inequalities with that value. A pair reported as removed has no admissible multiplicity vector; a surviving
pair may have none either. For the differentials, "admissible" means "not excluded for curves that are not
leaves of the web concerned": only `ω₃` has classified leaves.

**5.2 Result.**

| conditions | surviving pairs with `d ≥ 6` | `S1/d` |
|---|---|---|
| Miyaoka with `S2 = S1²/8` (Part 1) | 2167 | 0.333 .. 2.833 |
| + Bezout (nine cell lines, `x₁ = 0`, `x₂ = 0`) | 2158 | 0.333 .. 2.500 |
| + Theorem 7.7 | 2158 | |
| + `τ` | 2156 | 0.500 .. 2.500 |
| + degrees 4, 6 (twist 0), 7 (twist `−h`) | 2156 | |
| + degree 8, twist `−h` | 2155 | 0.571 .. 2.500 |
| + degree 9, twist `−h` (ten more inequalities) | 2155 | |

All 147 degrees from 6 to 152 keep survivors. Removed by the differentials: `(6, 2)` and `(7, 3)` by `τ`, `(6, 3)`
by the forms of degree 8; the nine pairs removed by Bezout have `S1/d > 2.5`. "Removed" here means: every curve
with that `(d, S1)` is a leaf of one of the webs concerned; for `(6, 2)` and `(7, 3)` with `m_B = 0` Theorem 3.1
excludes the curve outright. The full list after each step is in `data/kill_table.json`.

**5.3 Why the table hardly moves, and what was not run.** A differential with twist `−jh` and pole sums
`(p_A, p_B, p_O)` removes a nearly equidistributed vector only if `S1/d < 8j/(p_A + p_B + p_O)`; for `τ` this is
`2/3`, and no section found in degrees `≤ 9` does better (in degree 9 the best total is 20, i.e. `S1/d < 0.4`).
The survivors have `S1/d ≥ 0.57` and, above degree 30, `S1/d ≥ 1`. Run on the second machine (plain `python`,
10 to 15 minutes per job): `scan.py 9 -1`, `scan.py 9 -2`, `scan.py 10 -1` (two halves), `polevec.py 9 -1`.
**Not run:** the orders by triple point in degree 10 (spaces of dimension up to 30; the enumeration of maximal
order vectors would need an orbit-range option to stay within 30 minutes per job), and `scan.py 10 -2`. Given
that degree 9 has no section of twist `−2h` and that the pole sums grow with the degree, I do not expect either
to change the table.

## 6. Quotients (task 4)

**6.1 Genus gives nothing.** Let `E` be a curve of genus 1 on `V` over `Γ`, with `E → Γ̃` of group `(ℤ/2)^r`,
branched at `b` points (`b = 4` if `Γ̃` is rational, `b = 0` if it has genus 1). For a set `A` of seven or eight
cells the image of `E` in `X_A` is the quotient by the subgroup of sign changes of the released cells; its genus
is `1 + 2^{r'−2}(b' − 4)` with `b' ≤ b`, hence `≤ 1` with no condition on `Γ`. So compatibility with the 36
projections is automatic at the level of genera, in every degree. (In degrees 1 and 2, where the low-genus lifts
to the seven-square surfaces are classified and refereed, this is consistent: over a line or a smooth conic the
only curves of genus 1 on `V` are the 16 over the centre line.)

**6.2 What does transfer.**

- *Differentials.* A differential on the resolution of `X_A`, regular off its nodes, pulls back to a form on `V`
  whose weights vanish on the released cells and whose order along `E_x` is `≥ 0` over every triple point at which
  `X_A` is smooth (those of grid lines meeting the released cells). So quotient surfaces are a source of forms
  with poles over few triple points, which is what the survivors of section 5 require. `σ₄` is the first
  example (eight squares, centre released: poles only over type O). The engine of `surfaces/differentials/` and
  `scripts/lowq.py` can be compared on it.
- *The hourglass.* `V` maps onto the two hourglass surfaces (release `(1,−1), (−1,1)` or `(1,1), (−1,−1)`), which
  are quotients of a product of two curves of genus 9 by a group of order 16 (`exotic/REPORT.md`). The image of
  `E` is a curve of genus ≤ 1 there, so **`Γ` is the plane image of a curve of genus ≤ 1 on the hourglass
  surface**; once `seven/hourglass/` lists those, the classification on `V` is a finite check of their lifts
  (two more square roots; genus by Riemann–Hurwitz). For a curve `D` on the product, with stabiliser `G₀` and
  projections of degrees `d₁, d₂` to the factors, `2g(D) − 2 ≥ 16 d_i`, while `(2g(D) − 2)/|G₀|` is the orbifold
  Euler number of the image: `≤ n₂/2 + 3n₄/4` for an image of genus ≤ 1 passing `n₂` times through the 24 nodes
  and `n₄` times through the 16 points of type `¼(1,1)`. This bounds the degree of the image over the bases of
  both fibrations by the number of passages through those 40 points; it is the hourglass track's inequality to
  work out, and I did not duplicate it.
- *Poles on the two conics.* On the product the cotangent bundle splits, so every holomorphic 2-form `α ∧ β`
  gives a symmetric 2-differential `α·β`. The hourglass surface has `p_g = 7`, hence seven quadratic
  differentials off its singular points; Part 1 found no quadratic differential on `V` off the nodes. There is
  no contradiction: these forms have poles along the 16 curves over the conic `4(S² + SD + D²) = 3m²`, which the
  ansatz of Part 1 (poles on cell lines only) excludes. A scan allowing poles along the lifts of Carlson's two
  conics is a natural extension (not done).

**6.3 Negative curves and the field of definition** (input: Theorem F and Corollary F3 of
`exotic/second/REPORT.md`, unrefereed). On the resolution of a seven-square surface `K` is half the pull-back of a
line, so an image curve `Ē` of geometric genus `γ` with `n_A = deg(Ē → Γ)` and delta invariant `δ(Ē)` has

    Ē² = 2γ − 2 + 2δ(Ē) − n_A·d/2 ,      negative  iff  δ(Ē) < n_A·d/4 + 1 − γ ;

on `W` itself `E² = 2δ(E) − 3nd/2`, negative iff `δ(E) < 3nd/4`. So Corollary F3 covers exactly the curves whose
projections are not too singular. The conditions proved here (Theorem 7.7, Theorems 3.1 and 4.2, the degree
bound) restrict the multiplicities at the triple points; they bound `δ` neither from above nor from below, and I
can derive no statement about the sign of `Ē²` from them. Two facts that are available: (i) a smooth curve of
genus 1 on `W`, and any curve whose projections are smooth, is negative everywhere, hence defined over `ℚ(ζ₂₄)`
by F3 (the 16 known curves: over `ℚ(i)`); (ii) since the singular points of `E` lie over singular points of `Γ`,
`δ(E) ≤ n(d−1)(d−2)/2`, which gives negativity only for `d ≤ 3`, where everything is classified. For the Hodge
index bound see 6.4. (The corrected statement and proof of F3 are in `reviews/ns-field/REPORT.md`. As narrowed
there, a prime `≡ 1 mod 24` removes the splitting obstruction for such curves, but a finite-field search is
complete only where its chart and degree conditions are verified.)

**6.4 The Picard lattice** (input: `ρ(W) = 426`, `nine/picard/REPORT.md`). Let `Γ` not be a cell line and write
`[E] = E_inv + E_rest`, `E_inv` the average of the classes of the `256/n` conjugates of `E`. Then
`E_inv² = n²(d² − S2)/256` (Part 1, 5.5), `E_rest` is orthogonal to `h` and to the eight orbit sums of exceptional
curves, hence lies in a negative definite lattice of rank `426 − 9`, and

    −E_rest² = n²(d² − S2)/256 + 3nd/2 − 2δ(E) ≥ 0 .

So for given `(d, m_P, n, δ)` the class of `E` is one of finitely many vectors of prescribed norm in a definite
lattice, with prescribed intersection numbers with every exceptional curve (`Σ_{x over P} E·E_x = n·m_P/2`) and
with the known curves (ramification components, conics). With an explicit basis of `NS(W)` this is a finite
search for each small `(d, m_P)`; it also gives the upper bound `δ(E) ≤ 3nd/4 + n²(d² − S2)/512`. The component of
`[E]` in the isotypic piece of a character `T` is the anti-invariant part of the class of the image of `E` on the
double plane branched along the lines of `T`; for `|T| = 6` these are K3 surfaces, where a curve of genus ≤ 1 has
self-intersection `≥ −2`, which bounds that component from one side. I did not attempt the enumeration.

## 7. Statements for Lean

1. `Ñ − x₀N₁ ∈ (x·w)` with the polynomials of 1.2 (an explicit cofactor exists; `ring` after supplying it).
2. `x × (c × (c₀³, c₁³, c₂³)) ≡ (x₀c₀³ + x₁c₁³ + x₂c₂³)·c` modulo `x·c` (the Legendre transform of the Fermat field).
3. The 13 points with coordinates in `{0, ±1}` up to sign are exactly the solutions of `c_i³ = λ c_i` (finite).
4. The symbolic identities (L), (N) for `σ₄` and for the forms of 4.1 (polynomial identities in three variables,
   as in `scripts/lowq_forms.py`, `scripts/h4_forms.py`).
5. The reduction of section 5.1: for a convex `D₄`-invariant set of multiplicity vectors, the average over `D₄`
   stays in the set and does not increase `S2` (Jensen); the table of 5.2 is a finite exact computation.

Nothing is formalised; no Lean file was added in this chunk.

## 8. Reproduction

    sage-python nine/genus-one/scripts/lowq.py Q M [d4|klein|swap|flip] [NMAX]   # section 2.3; seconds to 2 minutes each
    sage-python nine/genus-one/scripts/lowq_forms.py                             # section 2.4
    sage-python nine/genus-one/scripts/polevec.py M N                            # section 4 (needs data/scan_m{M}_n{N}_*.json)
    sage-python nine/genus-one/scripts/h4_forms.py                               # section 4.1
    python3 nine/genus-one/scripts/collect_forms.py && python3 nine/genus-one/scripts/kill_table.py   # section 5
    sage-python nine/genus-one/scripts/g1e_resultant.py A                        # section 3 (Theorem 3.1)

Timings on the loaded machine: `lowq.py` 1 to 90 s per `(q, m)`; `polevec.py` 1 to 6 minutes; `kill_table.py`
one minute; `g1e_resultant.py A` 35 s (variant `B` stops with the message that the ratio is a first integral).
The scans of degrees 9 and 10 were run on the second machine with the plain `python` (numpy only).

## 9. Next

1. **Referee Theorem 3.1** (another model family; recompute `R` and its factorisation in Singular, redo the leaf
   test for the factors of degrees 8 and 44). It replaces Miyaoka and Magma in G1-E.
2. **More resultants of the same size.** Each is one job of about a minute: (a) pairs of webs among `τ`, `β₁`,
   `β₂`, `α₁`, `α₂`, `ο₁₂`, `ο₃₄`, `ω₃`: a curve violating two inequalities of Theorem 4.2 (or one of them together
   with the hypothesis of Theorem 7.2) lies over a common leaf, i.e. in `Res_a` of two tangent-line numerators;
   the result would turn those intersections of half-spaces into unconditional non-existence statements;
   (b) for curves missing the triple points of one type, constancy of the ratios of the forms regular there,
   along the web of whichever form vanishes: e.g. for `m_O = 0`, `m_A + m_B < d`: `β₁/ω₄` has poles over A, so use
   the forms of degree 6 with poles only over type O (to be extracted from `data/polevec_m6_n0.json`).
3. **Leaves of the webs of `β₁`, `α₁`, `ο₁₂` and `τ`.** No first integral on the dual plane exists (2.3). Their
   algebraic leaves of low degree can be found as in 3.1 from pairs of forms; a complete classification needs a
   new idea.
4. **Forms with poles along the lifts of Carlson's two conics** (6.2): extend the ansatz of the engine by powers
   of the two conic forms in the denominator, in the characters that descend to the hourglass surfaces; the
   product structure predicts seven quadratic differentials there. Then the classification of curves of genus
   ≤ 1 on the hourglass surfaces (`seven/hourglass/`) reduces the nine-square problem to finitely many lifts.
5. **Lattice enumeration** (6.4) for the smallest surviving pairs of section 5.2, once an explicit basis of
   `NS(W)` is available from the Picard tracks.
6. **Larger scans**: `polevec.py 10 -1` with an orbit-range option (51 jobs of a few minutes), `scan.py 10 -2`,
   and the low-`q` scan for weights that are not invariant under any symmetry (a search over all nine weights;
   the bound in `lowq.py` is ready for it, the cost is not estimated).
