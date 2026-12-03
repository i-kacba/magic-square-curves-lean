# Curves of genus one on the nine-square surface: first chunk

Track `nine-genus1`, 3 December 2026. Written by an AI agent; nothing here has been read by a person.
Every claim carries one of the status labels of this repository. "Computed" below always means the label
`computer algebra / numerics only`, with the script named.

## 0. Outcome

The curves of geometric genus 1 on the resolved nine-square surface are **not classified** here. What this chunk
establishes:

1. **Referee of Lemma G1-Z** (the smooth double cover `Z → V` branched exactly at the 256 nodes, from D. Carlson's
   public repository): **no significant issues found.** The proof is correct; section 5 gives it in a form checked
   line by line, a second proof through divisor classes (which shows more: the nodes over any *even* number of
   triple points form an even set), and an exact machine check at all 256 nodes (`scripts/g1z_check.py`).
   Status: `written proof, independently refereed` (the referee report `reviews/genus-one-degree-bound/REPORT.md`
   of another model family and this section agree; no person has read either).
2. **The degree bound `d ≤ 152`** (G1-B, from Miyaoka's Theorem 1.3 (i) with his Remark G, quoted in
   `literature/MIYAOKA.md`): the three inequalities and the scan were re-derived independently
   (`scripts/survivors.py`): same table `D(0..12)`, same maximum 152. I also read Miyaoka's proof for the one
   point that matters: assertion (i) is proved for the pair `(X, αC)` through a log resolution, and no step uses
   that `C` is irreducible or connected (section 5.6). Status of G1-B: `written proof, independently refereed`
   (same referee report), resting on a published theorem.
3. **A validated linear-algebra framework** for symmetric differentials on the resolution `W` of `V`, with twist
   by the hyperplane class `h` and prescribed order along the exceptional curves `E` (section 3;
   `scripts/symdiff.py`). Validation (section 4): it recovers Carlson's `ω₄` exactly over `ℚ`; it reproduces the
   trivial-character table of Carlson's repository for `m ≤ 8` with independent code; and its dimensions equal
   the Riemann–Roch numbers of section 2 **exactly** at large positive twist (seven comparisons at twist `6h`).
4. **Riemann–Roch numbers** (section 2, `scripts/rr_numbers.py`): regular sections of `S^mΩ_W` are forced from
   `m = 47` (the bound 8448 of Bruin–Thomas–Várilly-Alvarado), of `S^mΩ_W(−h)` from `m = 63`, of `S^mΩ_W(−2h)`
   from `m = 79`; sections over `V` minus the nodes are forced from `m = 7` (untwisted), `m = 10` (twist `−h`),
   `m = 12` (twist `−2h`).
5. **New explicit differentials and what they kill** (sections 6, 7). The scan found a *twisted* quartic
   differential, far below the Riemann–Roch range:

   > `τ = z₀₀ · P₉(x; x×dx) / ∏_c ℓ_c²`, a section of `S⁴Ω(−h)` over `V` minus the nodes, with poles of order 1
   > along the exceptional curves over the four triple points on the centre line and of order 2 over the other four.

   It is unique in degree 4. For twist `−h` there is no other in degrees `≤ 6`, in degree 7 there is only
   `τ·ω₃`, and in degree 8 there are 69, none with poles of order `≤ 1` on all of `E` and only `ω₄·τ` with poles
   `≤ 2`; for twist `−2h` there is none in degrees `≤ 6`. Consequence (Theorem 7.2): **every curve of geometric
   genus ≤ 1 on `W` whose plane image `Γ` of degree `d` satisfies `m_A + m_B + 2 m_O < d` lies over a cell line or
   over an integral curve of the explicit plane 4-web `P₉ = 0`** (`m_A, m_B, m_O`: sums of the multiplicities
   of `Γ` at the triple points of types A, B, O of section 1). In particular this holds for every curve missing
   the nodes and for every curve with `2·S1 < d`.
6. **A complete answer in a half-space** (Theorem 7.7). The cubic differential `ω₃` of Carlson's repository
   vanishes to order 1 along the 64 exceptional curves over the type A triple points and has simple poles along
   the 64 over type B. Its plane 3-web has the rational first integral `κ₃ = p²(u² − 1)/(u²(p² − 1))` in the
   coordinates `(p, u)` of the tangent line `b = pa − u`; its leaves are 13 lines and the rational sextics
   `(Y₀³ : −λY₁³ : −(1−λ)Y₂³)`, `Y₀² = λY₁² + (1−λ)Y₂²`, over which every component has genus ≥ 5. Hence:
   **every curve of geometric genus 1 on `W` has `m_B ≥ m_A`** (the multiplicity of its plane image at the two
   diagonal triple points `(0:1:±1)` is at least that at `(0:1:0)`, `(0:0:1)`), and the curves of genus 0 with
   `m_B ≤ m_A` are exactly the 128 conics. This uses neither Miyaoka's inequality nor Magma.
7. **How far this cuts the range `6 ≤ d ≤ 152`** (section 9): not far yet. The pairs `(d, S1)` that survive
   Miyaoka's inequalities have `S1/d` between 0.33 and 2.83, and for large `d` they concentrate at
   `S1/d ≈ 1.14`. A section of `S^mΩ(−jh + pE)` kills the curves with `p·S1 < j·d`; to empty a degree
   one needs `j/p` above the largest surviving `S1/d` of that degree. `τ` (`j/p` between 1/2 and 1) removes the
   pairs `(6,2)`, `(7,3)` and all pairs with `d ≤ 5`, `S1 < d/2`, in the sense of item 5; `ω₃` removes the
   half-space `m_B < m_A` completely, but the survivors are nearly equidistributed, so no degree disappears.
   Sections with `j/p > 3` would remove everything; Riemann–Roch guarantees them only from `m = 63` (`p = 0`) or `m = 75` (`j = 3, p = 1`).
8. **Assessment of line (b)** (`ω₄` alone, section 8): Carlson's repository already contains the answer (its
   round-17 report: the restriction of `ω₄` to a curve of genus 1 is a non-zero constant, and this is equivalent
   to Riemann–Hurwitz; no degree bound follows). My independent local analysis agrees and adds the explicit local
   normal forms; its useful consequences are listed in section 8 (the cover `C̃ → Γ̃` branches only over the 20
   multiple points; every crossing of an exceptional curve is transversal, so the number `r` in the degree bound
   equals `N1` exactly).

Nothing here is Lean-verified. Section 10 lists what can be formalised now.

## 1. Setting and notation

`x = (x₀ : x₁ : x₂) = (m : S : D)`; cells `c = (i, j) ∈ {−1,0,1}²`; cell forms `ℓ_c = x₀ + i x₁ + j x₂`
(Carlson's `(E, α, β)` is `(x₀, x₁, x₂)`). `V ⊂ ℙ⁸`: `z_c² = ℓ_c(x)`; `π : V → ℙ²`, Galois with group
`G = {±1}⁹/±1`; `ρ : W → V` the minimal resolution (`W` is `Ṽ` elsewhere in this repository); `E_x` the
exceptional curve over a node `x`, `E = Σ_x E_x`; `h = ρ*O_V(1)` (so `π*O(1) = 2h`, `h² = 64`, `K_W = 3h`,
`h·E_x = 0`); `R_c = {z_c = 0} ⊂ V`.

The eight grid lines (collinear triples of cells) give the eight triple points of the arrangement. Three types,
which are the three orbits of the dihedral group `D₄` of the grid:

| type | triple points | grid lines |
|---|---|---|
| A | `(0:1:0)`, `(0:0:1)` | the row and the column through the centre |
| B | `(0:1:1)`, `(0:1:−1)` | the two diagonals |
| O | `(1:±1:0)`, `(1:0:±1)` | the four rows and columns not through the centre |

A and B lie on the centre line `x₀ = 0`; O does not. There are 12 double points and no other multiple point
(`scripts/rr_numbers.py` checks the counts 8, 12 and the numbers of special points per line, triple + double: 2 + 4 on
the four lines `(±1,0), (0,±1)`, 3 + 2 on the four lines `(±1,±1)`, 4 + 0 on the centre line).

For an irreducible curve `C ⊂ W`, not exceptional: `Γ = π(ρ(C))` of degree `d`; `m_P = mult_P(Γ)` at a triple
point `P`; `S1 = Σ_P m_P`, `S2 = Σ_P m_P²`; `m_A, m_B, m_O` the sums of `m_P` over the triple points of one type.
For the `G`-orbit `D = Σ gC` of a curve whose image `Γ` is **not a cell line**: `D·h = 128 d`, `D·E_x = 4 m_P` for
each of the 32 nodes over `P` (Lemma G1-n of Carlson's repository; re-derived in 5.5). For any `C`, with `n` the
degree of `C → Γ`: `2·C·h = n·d` and `2·Σ_{x over P} C·E_x = n·m_P` (proof of Proposition 3.3).

`w = x × dx = (x₁dx₂ − x₂dx₁, x₂dx₀ − x₀dx₂, x₀dx₁ − x₁dx₀)`. Every section of `S^mΩ_{ℙ²}(2m + a)`, `a ≥ 0`, is
`P(x; w)` with `P` bihomogeneous of bidegree `(a, m)`, unique modulo `x·w` (Euler sequence: `Ω(2) ≅ T(−1)` is a
quotient of `O³`, and `H¹(ℙ², S^{m−1}(O³)(a−1)) = 0`).

## 2. Riemann–Roch and the nodes

All numbers of this section are recomputed by `scripts/rr_numbers.py` (exact, one second).

**2.1 Invariants** (`written proof, unrefereed`; agrees with Auel–Singer and with Carlson). Strata of the plane:
complement of the lines `e = 13`, lines minus special points `e = −30`, 12 double points, 8 triple points; fibres
of `π` have 256, 128, 64, 32 points. So `e(V) = 256·13 − 128·30 + 64·12 + 32·8 = 512`, `c₂(W) = 512 + 256 = 768`;
`K_V = π*(K_{ℙ²} + ½·9H) = π*(3H/2)`, `K_W² = 256·9/4 = 576`; `χ(O_W) = 112`. For the double cover `Z` of
section 5: `K_Z² = 1152`, `c₂(Z) = 2·512 − 256 = 768`, `χ(O_Z) = 160`.

**2.2 Riemann–Roch for symmetric powers** (`written proof, unrefereed`; standard). On a smooth projective surface
`X` and for a line bundle `L`,

    χ(S^mΩ_X ⊗ L) = (m+1)/12 · [(2m² − 2m + 1) K² − (2m² + 4m − 1) c₂] + m(m+1)/2 · K·L + (m+1)/2 · (L² − K·L).

(Chern roots `a, b` of `Ω`: `ch₁(S^m) = m(m+1)/2 · K`, `ch₂(S^m) = m(m+1)/12 · [(2m+1)K² − (2m+4)c₂]`; Todd class
`1 − K/2 + χ`.) Check at `m = 1`: `χ(Ω_X) = (K² − 5c₂)/6 = 2q − h^{1,1}`. Hence

    χ(W, S^mΩ_W(n h)) = −16(m+1)(2m² + 22m − 7) + 96 n m(m+1) + (m+1)(32n² − 96n).

At `m = 1`, `n = 0` this is `−544`: `h^{1,1}(W) = 544` (the upper bound for the Picard number quoted from
Auel–Singer).

**2.3 Lemma (the exact condition at a node).** Let `(V, x)` be a node, `ϖ : (ℂ², 0) → (V, x)` its smooth double
cover (`ξ ↦ −ξ`), `δ = ξ₁dξ₂ − ξ₂dξ₁`. Let `Φ = Σ_d Φ^{(d)}` be the expansion of an invariant symmetric
`m`-differential on `(ℂ², 0)` into parts whose coefficients are homogeneous of degree `d` (invariance means
`d ≡ m mod 2`). Then, for an integer `p`, `Φ` descends to a section with pole of order at most `p` along `E_x`
(for `p < 0`: a zero of order at least `−p`) if and only if

    δ^{(m−d)/2 − p}  divides  Φ^{(d)}        for every d with (m − d)/2 − p > 0.

Every invariant `Φ` has pole order at most `⌊m/2⌋`.

*Proof.* In the chart `ξ₁ = ζ`, `ξ₂ = ζη` of the blow-up of `ℂ²`, `Z = ζ²` and `η` are coordinates on `W`,
`E_x = {Z = 0}`. `Φ^{(d)}(ξ; dξ)` becomes `ζ^d Φ^{(d)}((1, η); (1, η)dζ + (0, 1)ζ dη)`; its coefficient of
`dζ^{m−l} dη^l` is `ζ^{d+l}` times the coefficient `a_{d,l}(η)` of `ε^l` in `Φ^{(d)}((1,η); (1, η + ε))`. With
`dζ = dZ/(2ζ)` this is `2^{l−m} Z^{(d + 2l − m)/2} a_{d,l}(η) dZ^{m−l} dη^l`. So the order along `E_x` is at least
`−p` iff `a_{d,l} = 0` whenever `(d + 2l − m)/2 < −p`, that is, iff the binary form `v ↦ Φ^{(d)}(ξ; v)` vanishes
at `v = ξ` to order at least `(m − d)/2 − p`, for all `ξ`; and `δ(ξ; v) = ξ₁v₂ − ξ₂v₁` is the linear form in `v`
vanishing at `v = ξ`. The other chart is symmetric. The last sentence: `(d − m)/2 ≥ −⌊m/2⌋`. ∎

For `p = 0` this is the criterion used in Carlson's repository (its statements G1-6 and G1X-1) and in
Bruin–Thomas–Várilly-Alvarado; it was derived here before reading those. The number of linear conditions is

    cond(m, p) = Σ_{d ≡ m (2), 0 ≤ d < m − 2p} [ (d+1)(m+1) − (d−k+1)₊ (m−k+1)₊ ],   k = (m−d)/2 − p,

with `cond(m, 0) = (11/108) m³ + O(m²)` (the constant of Bogomolov–De Oliveira) and `cond(m, ⌊m/2⌋) = 0`.

**2.4 The orbifold Euler characteristic.** Let `S^{[m]}(n)` be the reflexive sheaf on `V` whose sections are the
sections of `S^mΩ(nh)` over `V` minus the nodes. Then

    χ(V, S^{[m]}(n)) = χ(W, S^mΩ_W(nh)) + 256 · (m+1)(2m² + 4m − 1 + (−1)^m)/8
                     = (m+1)(32m² − 224m + 80 + 32(−1)^m + 96 n m + 32 n² − 96 n).

*Proof* (`written proof, unrefereed`; uses the cover `Z` of section 5). `S^{[m]}(n)` is the invariant part of
`ψ_*S^mΩ_Z(nh)` under the involution `ι` of `Z`, so its Euler characteristic is
`½[χ(Z, S^mΩ_Z(nh)) + Σ_{fixed points} tr(ι | S^mΩ)/det(1 − dι)]` (holomorphic Lefschetz): 256 fixed points,
trace `(−1)^m (m+1)`, determinant 4. With 2.2 on `Z` this gives the second expression. Independent check of the
node term: for a Kummer surface (16 nodes, `χ(Km, S^mΩ) = −2(m+1)(2m²+4m−1)`, invariants of the abelian surface
`2(−1)^m(m+1)`) the same node term results; the script asserts both. ∎

**2.5 Lower bounds.** For `m > 2 + 2j/3`, `j ≥ 0` and any integer `p ≤ ⌊m/2⌋`:

    h⁰(W, S^mΩ_W(−jh + pE)) ≥ LB(m, j, p) := χ(V, S^{[m]}(−j)) − 256·cond(m, p).

*Proof* (`written proof, unrefereed`). The sections on the left are the sections of `S^{[m]}(−j)` satisfying
`cond(m, p)` linear conditions at each node (2.3). `H²(V, S^{[m]}(−j))` is a summand of `H²(Z, S^mΩ_Z(−jh))`, dual
to `H⁰(Z, S^mT_Z((3+j)h))`. `K_Z` is ample (5.2), so `T_Z` is `K_Z`-polystable (Aubin–Yau) and `S^mT_Z` is
semistable of slope `−192m` with respect to `h`; a non-zero section would give `−128(3 + j) ≤ −192m`. ∎

Results (the script prints the full tables):

| twist | regular on `W` (`p = 0`) | over `V` minus the nodes (`p = ⌊m/2⌋`) |
|---|---|---|
| `0` | `m ≥ 47`: `LB(47,0,0) = 8448`, `LB(46,0,0) = −1968` | `m ≥ 7`: `LB = 384` |
| `−h` | `m ≥ 63`: `LB = 20736` | `m ≥ 10`: `LB = 2640` |
| `−2h` | `m ≥ 79`: `LB = 35328` | `m ≥ 12`: `LB = 624` |
| `−3h` | `m ≥ 94` | `m ≥ 15` |

The numbers 47 and 8448 are those of Bruin–Thomas–Várilly-Alvarado (Theorem 1.5 and its proof); 47 and 79 are
those of Carlson's repository (its G1-8, where the twist is by `H = 2h`). The leading coefficient for `p = 0` is
`−32 + 256·(1/4 − 11/108) = 160/27 > 0`: `Ω_W` is big (Bogomolov–De Oliveira's count; this is the content of
BTVA's theorem). For intermediate pole orders the least `m` with `LB > 0` is, for `j = 1`: `p = 1: 43`, `p = 2: 25`,
`p = 3: 14`, `p = 4: 11`, `p ≥ 5: 10`; for `j = 2`: `p = 1: 59`, `2: 41`, `3: 25`, `4: 17`, `5: 13`, `≥ 6: 12`.

These are lower bounds from Euler characteristics. The actual spaces are larger in low degree: `ω₄` (`m = 4`),
`ω₃`, `τ` and the sixteen quartic differentials off the nodes (section 6) all lie below every threshold.

## 3. The framework

**3.1 Eigenspaces.** The group `{±1}⁹` acts on `V` and on `O_V(n)`; its characters on sections of
`S^mΩ ⊗ O(n)` are the subsets `T` of the cells with `|T| ≡ n mod 2`. A rational section in the character `T` is

    ω = z^T · P(x; w) / ∏_c ℓ_c^{e_c},   z^T = ∏_{c∈T} z_c,   P of bidegree (a, m),   a = Σ_c e_c + (n − |T|)/2 − 2m.

A section is regular (anywhere) iff each of its eigen-components is.

**3.2 Conditions.** Take `e_c = ⌊(m + [c ∈ T])/2⌋`.

- **(L)** *(Carlson, Lemma 3.2 of aiXiv:2612.00004, with the twist added.)* `ω` is regular at the generic point of
  every component of `R_c` iff, in local coordinates `(f, s)` of the plane with `f` an equation of `L_c`, the
  coefficient of `df^k ds^{m−k}` in `P` vanishes along `L_c` to order at least `e_c − ⌊(k + [c∈T])/2⌋`, `k = 0..m`.
  (Upstairs `w² = f`, `df = 2w dw`, and `z_c/z_{c'}` has valuation 1; the twist only changes `a`, because `O_V(1)`
  is trivialised near the generic point of `R_c` by another coordinate `z_{c'}`.) With `e_c` as above these poles are
  the largest possible, and (L) on the nine lines describes exactly the sections over `V` minus the nodes
  (regularity in codimension 1 on a normal surface).
- **(N)** At the triple point `P` of the grid line `g`, with `(A, B)` affine coordinates centred at `P`,
  `P^{(D)}` the part of the local numerator of degree `D` in `(A, B)`, `e_g = Σ_{c∈g} e_c`, `τ_g = |T ∩ g|` and an
  integer `μ`: `ω` has order at least `μ` along the 32 exceptional curves over `P` iff

      (A dB − B dA)^{k_D}  divides  P^{(D)}   for every D with  k_D := 2e_g − m − τ_g − 2D + μ > 0.

*Proof of (N)* (`written proof, unrefereed`). `W` is the `(ℤ/2)⁸`-cover of `Y = Bl₈ℙ²` branched with index 2 along
the strict transforms of the nine lines and the eight exceptional curves `e_P`: in the chart `A = u`, `B = us'`,
`ℓ_P = u`, `ℓ_Q = us'`, `ℓ_M = u(1+s')/2`, so over a general point of `e_P` the cover is `y_P² = u` followed by an
étale cover. `z^T` has valuation `τ_g` along `E_x` (each of `z_P, z_Q, z_M` has valuation 1). A term of `P^{(D)}`
contributes to the coefficient of `du^{m−l}ds'^l` with `u`-order `D + l − e_g` (from `dB = s'du + u ds'`); in the
uniformiser `y_P` the order of `z^T·`(that term) along `E_x` is `τ_g + 2(D + l − e_g) + (m − l)`, which is `≥ μ`
iff `l ≥ k_D`. The coefficient of `ds'^l` in `P^{(D)}(1, s'; du, s'du + u ds')` is the `l`-th Taylor coefficient of
the binary form `P^{(D)}((A,B); ·)` at the radial direction, as in 2.3. Multiplying the numerator by a unit does
not affect the condition (`k_{D−i} ≥ k_D`), so the other six cell forms and the choice of lift play no role. ∎

(N) with `μ = 0` and `T = ∅` contains Carlson's sufficient criterion (`o ≥ e − m/2`) and is equivalent to the
criterion G1X-1 of his repository; the general `μ` (zeros and poles along `E`) and the twist are what this track adds.

**3.3 Proposition (what a section kills).** Let `ω` be a section of `S^mΩ_W(−jh)` over `W` minus `E` with order at
least `−p_P` along the exceptional curves over each triple point `P` (`p_P ∈ ℤ`), in a character `T`, and
`η = P(x;w)/∏ℓ^{e}` its plane tensor. Let `C ⊂ W` be an irreducible curve of geometric genus `g`, not exceptional,
`Γ` its plane image, of degree `d`. If

    Σ_P p_P m_P < j·d            (g = 1),        Σ_P p_P m_P ≤ j·d        (g = 0),

then `Γ` is a cell line `L_c` with `c ∈ T`, or `Γ` is an integral curve of the plane web `P(x; x×dx) = 0`.
If `g = 1` and `Σ_P p_P m_P = j·d`, the pull-back of `ω` to the normalisation of `C` is zero or has no zero.

*Proof* (`written proof, unrefereed`). `ν^*ω` is a section of `K^m ⊗ ν^*O(−jh + Σ_x p_x E_x)` on the normalisation,
of degree `m(2g−2) − j·C·h + Σ_x p_x C·E_x`. Let `n` be the degree of `C → Γ`. Since `2h` is the pull-back of a line,
`2·C·h = n·d`. Let `ψ : W → Y` be the map to the blow-up `Y` of the plane at the eight triple points, `F_P` its
exceptional curves and `Γ'` the strict transform of `Γ`; then `ψ^*F_P = 2Σ_{x over P} E_x` and
`2·Σ_{x over P} C·E_x = C·ψ^*F_P = n·Γ'·F_P = n·m_P`. So the degree is `m(2g − 2) + (n/2)(Σ_P p_P m_P − j·d)`. Negative
degree forces `ν^*ω = 0`; then `z^T ≡ 0` on `C` or `ν^*π^*η = 0`. ∎

*Correction (after the interim note of the referee of this report; the statement is unchanged).* An earlier
version of this proof wrote `C·h = 128d/N'` and `Σ_{x over P} C·E_x = 128m_P/N'` with `N'` the number of components
of the orbit of `C`; that is right when `Γ` is not a cell line and wrong by a factor 2 when it is (then the
preimage of `Γ` is twice the reduced curve). The factors above hold in both cases. Test on a curve `C` of genus 1
over the centre line: `d = 1`, `n = 8`, `m_P = 1` at four triple points, so `C·h = 4` and `C·E_x` sums to 4 over
each of them, 16 crossings of exceptional curves in all, as counted directly (a `(ℤ/2)³`-cover of the line with
four points over each of its four branch points).

**3.4 Implementation** (`scripts/symdiff.py`, `scripts/modlin.py`). Unknowns: the coefficients of `P` on the
standard monomials `x^A w^B` (not divisible by `x₀w₀`). (L) and (N) are imposed at sample points, with more points
than the degree of the polynomial identity they stand for (`a + m + 2` points on each line, `D_max + m + 2`
directions at each triple point), modulo the prime `2¹⁹ − 1`; the kernel is computed by a blocked LU in exact
float arithmetic. A dimension found modulo `p` is an upper bound over `ℚ`; zero is a proof of zero. Explicit forms
are reconstructed over `ℚ` from five primes, checked modulo a sixth with other sample points, and then verified by
an independent symbolic substitution (`scripts/explicit_forms.py`, function `verify_form`), which does not share
the sampling code. Dimensions depend only on the `D₄`-orbit of `T` (51 orbits for each parity).

## 4. Validation

All `computer algebra / numerics only`. Logs of the runs are not in the repository; every line below is
reproduced by the command given.

1. **`ω₄`.** `(m, n, T) = (4, 0, ∅)`: 440 unknowns, 6 sections off the nodes, 1 regular on `W`, 0 vanishing on `E`.
   Over `ℚ` the regular one equals Carlson's `Ñ·∏_{c≠centre}ℓ_c` (scalar 1), and his numerator passes the symbolic
   check of (L) on nine lines and (N) at eight triple points; it fails `μ = 1` (negative control).
   `sage-python scripts/explicit_forms.py`.
2. **Trivial character, `m = 2..8`.** Sections off the nodes: 0, 0, 6, 0, 10, 10, 33; regular: 0, 0, 1, 0, 0, 0, 1.
   These are the numbers of the table in Carlson's repository (`round17_tensor_scan/TENSOR_SCAN.md`, 3.1),
   obtained there with other code, another chart and another prime. `sage-python scripts/scan.py M 0 --trivial`.
3. **Riemann–Roch at large twist.** For `n ≫ 0` all higher cohomology vanishes and the dimensions must equal
   the numbers of section 2. Sum over all 256 characters (51 orbits), modulo `p`:

   | `(m, n)` | off the nodes: computed / `χ` | regular: computed / predicted | zero on `E`: computed / predicted |
   |---|---|---|---|
   | `(1, 5)` | 1312 / 1312 | 1312 / 1312 | 554 / 544 |
   | `(1, 6)` | 2016 / 2016 | 2016 / 2016 | 1248 / 1248 |
   | `(2, 5)` | 3216 / 3216 | 2448 / 2448 | 1168 / 1168 |
   | `(2, 6)` | 4560 / 4560 | 3792 / 3792 | 2512 / 2512 |

   Predicted = `χ(V, S^{[m]}(n)) − 256·cond(m, p)` with `p = ⌊m/2⌋, 0, −1`. All entries agree at `n = 6`; at `n = 5`
   one entry exceeds the prediction by 10, and at `n = 3, 4` several do (316, 737 for `m = 1`): there `H¹ ≠ 0`.
   Since the prediction is a lower bound and the computed value an upper bound, equality proves both. This tests
   (L), (N) with poles and zeros, the twist and the character bookkeeping against a computation that shares
   nothing with them. `sage-python scripts/scan.py M N` and `python3 scripts/rr_numbers.py`.
4. **`ω₃`.** The scan finds exactly one section off the nodes in degree 3, in the character
   `T = {(±1,0), (0,±1)}` and with a pole of order 1 somewhere on `E`: Carlson's `ω₃`, with the poles his
   repository states (over the two diagonal triple points). Its zeros along `E` are new information (section 7).

## 5. Referee report on G1-Z and G1-B

Source: `experiments/genus1_bound/` of `github.com/drew2apps/magic-square-of-squares-lean` at release 0.8.3
(AI-written; its own header says no person has read it). I read `README.md`, `G1B_NOTE.md` and the relevant parts
of `G1C.md`. **Verdict: no significant issues found in G1-Z, G1-n, the three inequalities, or the bound 152.**
While this was written, an independent referee of another model family reached the same verdict
(`reviews/genus-one-degree-bound/REPORT.md`, "confirmed with stated caveats"), and the literature track quoted
Miyaoka's statements verbatim (`literature/MIYAOKA.md`); cite those for the bound. What this section adds: a
second proof of evenness with a refinement (5.3), a machine check at all 256 nodes (5.4), and the reading of
Miyaoka's proof for reducible curves (5.6).

**5.1 Statement G1-Z.** For a grid line `g = (P, M, Q)` (so `ℓ_P + ℓ_Q = 2ℓ_M`) put `φ_g = z_P + i z_Q`,
`φ̄_g = z_P − i z_Q` (`i² = −1`), and `F = ∏_g φ_g / z₀₀⁸`. The normalisation `ψ : Z → V` of `V` in `ℂ(V)(√F)` is a
smooth surface, `ψ` is a double cover, étale over the smooth locus of `V` and with one point over each node.

**5.2 Proof** (`written proof, unrefereed`; the argument of `G1B_NOTE.md` §2, rechecked).

(a) `φ_g φ̄_g = z_P² + z_Q² = 2z_M²` on `V`. `R_M` is reduced, and on each of its irreducible components `z_P/z_Q` is
a constant square root of `−1`. Let `R_M⁻` be the union of the components with `z_P = −i z_Q`. At a general point of
`R_M⁻`, `φ̄_g = 2z_P` is a unit, so `φ_g = 2z_M²/φ̄_g` vanishes to order 2; elsewhere on the smooth locus `φ_g` is a
unit. So `div φ_g = 2R_M⁻` and `div F = 2(Σ_g R_{M(g)}⁻ − 4R₀₀)`: on the smooth locus `F` is locally a unit times a
square, and `ψ` is étale there.

(b) Let `x` be a node over the triple point of `g₀ = (P, M, Q)`. The germ `(V, x)` is the cone
`z_P² + z_Q² = 2z_M²` (the other six coordinates are units), i.e. `(ℂ², 0)/±1` by `z_P = ξ₁² + ξ₂²`,
`z_Q = −i(ξ₁² − ξ₂²)`, `z_M = √2 ξ₁ξ₂`; then `φ_{g₀} = 2ξ₁²`. For another grid line `g`: if its middle cell is not
on `g₀`, then `φ_g φ̄_g = 2z_{M(g)}²` is a unit at `x`, so `φ_g` is a unit. If its middle cell is on `g₀`, its two
outer cells are not (two grid lines share at most one cell), so `φ_g + φ̄_g = 2z_{P(g)}` is a unit at `x`: at most
one of `φ_g, φ̄_g` vanishes at `x`, and `φ_g` is a unit or equals `2z_{M(g)}²/`unit, where `z_{M(g)}` is one of the
three even functions `z_P, z_Q, z_M`. Finally `z₀₀⁸ = (z₀₀⁴)²`. Hence `F = ξ₁² · u · k²` with `u` an even unit and `k`
an even meromorphic function: `√F` generates over the field of even functions the same extension as `ξ₁`, and the
normalisation of `ℂ{ξ}^{even}` in it is `ℂ{ξ₁, ξ₂}`. So `Z` is smooth over `x`, with one point, and `ψ` is the
quotient by `ξ ↦ −ξ` there. ∎

Consequences, as in the source: `K_Z = ψ^*K_V` is ample, `K_Z² = 1152`, `c₂(Z) = 768`, `χ(O_Z) = 160`,
`c₁²(Z) > c₂(Z)`.

**5.3 Second proof of evenness, and a refinement** (`written proof, unrefereed`; new here). On `W`, the divisor of
the section `φ_g` of `O(h)` is `2R̃_{M}⁻ + Σ_{x over g} E_x + 2Σ' E_x`: along `E_x` for `x` over `g`,
`φ_g = 2ξ₁²` and `Z = ζ²` is the local equation of `E_x` in the chart `ξ₁ = ζ` (order 1); along `E_x` for the other
nodes where `φ_g` vanishes, it is `2z_{M}²/`unit and `z_M` has order 1 (order 2). Hence

    Σ_{x over g} E_x ≡ h   in Pic(W)/2,   for each of the eight grid lines g separately.

So the 32 nodes over one triple point are not an even set by themselves, but **the nodes over any even number of
triple points form an even set** (64, 128, 192 or 256 nodes), and `ΣE_x ≡ 8h ≡ 0`: the full set is even, which is
G1-Z. (Check of the necessary condition `t ≡ 0 mod 4` and of `χ`: the double cover branched along `t` nodes has
`χ = 2·112 − t/4`, an integer in each case; 160 for `t = 256`.) The intermediate covers are not used below; they
give further smooth models on which Miyaoka's inequality can be applied (computed in 9.3: they do not improve the
bound in the symmetric worst case).

**5.4 Machine check** (`computer algebra / numerics only`): `sage-python scripts/g1z_check.py` enumerates the 256
nodes over `ℚ(ζ₈)`, checks that they lie on `V` with Jacobian rank 5 (rank 6 at a random smooth point), that at
each node the factor of the node's own grid line is `2ξ₁²` on the tangent cone and each of the other seven factors
is a unit or of the form `2z_M²/`unit in the sense of (b), and the two identities used. Output: see section 11.

**5.5 G1-n and the three inequalities.** Re-derived: `D·E_x = 4m_P` (the leading form of the equation of `Γ` at `P`
pulls back to a form of degree `4m_P` in `ξ`, because `ℓ_P = z_P²`, `ℓ_Q = z_Q²` are algebraically independent
quartic forms); `D² = 256d² − N2/2`, `K_W·D = 384d` on `W`; `D_Z² = 512d²`, `K_Z·D_Z = 768d`,
`Σ(g_i − 1) = r/2` on `Z`; `D'² = 512d² − N2`, `K·D' = 768d + N1` on the blow-up `Z'`; `N1 = 128·S1`,
`N2 = 512·S2`. With Miyaoka's Theorem 1.3 (i) and Remark G these give the forms `F_W, F_Z, F_{Z'}` of
`G1B_NOTE.md` §4; I agree with every entry. `scripts/survivors.py` recomputes the scan with its own code: the
largest surviving degree is 152 and `D(0..12) = 4, 5, 6, 7, 7, 8, 9, 10, 11, 12, 12, 13, 14`. Replacing `S2 = S1²/8`
by the least sum of eight integer squares does not change 152.

**5.6 Miyaoka's proof and reducible curves.** Remark G is an assertion without separate proof, so I read §3 of
Miyaoka's paper (Publ. RIMS 44 (2008), pp. 411–416) with a reduced, reducible, possibly disconnected `C`:
the blow-up of the singular points of `C` and the log resolution (p. 411–412) make sense for any reduced curve,
with `m_i ≥ 2` at the first `s` centres; the Chern classes of the orbibundle `E_α` (p. 413) use only
`(K + C̃)·C̃ = Σ(2g_i − 2)` for the smooth, possibly disconnected strict transform, which is the definition of
`g` in Remark G; Lemmas 3.1, 3.3, 3.4 and Proposition 3.5 are computations with multiplicities and Zariski
decompositions supported on exceptional curves; the adjunction formula `C² + CK − Σm_i(m_i−1) = 2g − 2` (p. 415)
holds for reduced curves with that `g`; and the inequality applied at the end (Miyaoka 1984, Theorem 1.1) concerns
the bundle, not the curve. Irreducibility enters only in assertions (ii), (iii) (`C² + CK ≥ 0`, Hodge index). So I
find no gap in Remark G for assertion (i). Hypotheses in the application: `W`, `Z`, `Z'` are smooth projective of
Kodaira dimension 2; `D`, `D_Z`, `D'` are reduced; `α ∈ [0, 1]`.

**5.7 What in that folder is unproved or rests on outside computation.**
- G1-Q4 and G1-Q5 (no curve of genus 1 over a plane quartic or quintic) rest on Gröbner bases run in an online
  Magma calculator (39 of the 48 quintic classes on Magma alone); G1-E (every curve of genus 1 meets `E`) and G1-S
  (`d ≥ 6`, `S1 ≥ 2`) inherit this. Not rechecked here. Section 7 gives a route to G1-E that needs neither Magma nor
  Miyaoka.
- The 16 curves over the centre line are the only *known* curves of genus 1; that they are the only ones is open.
- In `G1C.md` §10.1 the bound "`r ≤ N1`" can be replaced by `r = N1` (section 8, item 4); this changes no number.

## 6. Dimension tables

`computer algebra / numerics only`; modulo `p = 524287`; data in `data/scan_m*_n*_p524287.json` (one record per
`D₄`-orbit of characters, with the dimensions for every order `μ` along `E` from `−⌊m/2⌋` to `1`).
`off` = sections over `V` minus the nodes; `pole ≤ k` = order `≥ −k` along every exceptional curve; totals over
all 256 characters of the parity of the twist.

| `m` | twist `0`: off / pole ≤ 1 / regular | twist `−h`: off | twist `−2h`: off |
|---|---|---|---|
| 1 | 0 / 0 / 0 | – | – |
| 2 | 0 / 0 / 0 | 0 | 0 |
| 3 | 1 / 1 / 0 | 0 | 0 |
| 4 | 16 / 1 / 1 | 1 | 0 |
| 5 | 12 / 0 / 0 | 0 | 0 |
| 6 | 226 / 0 / 0 | 0 | 0 |
| 7 | (trivial character only: 10 / 1 / 0) | 1 | – |
| 8 | (trivial character only: 33 / 1 / 1) | 69 | – |

Characters carrying the sections off the nodes (orbit representative, orbit size, dimension):

- `m = 3`: `{(−1,0),(0,−1),(0,1),(1,0)}` ×1: 1 (`ω₃`).
- `m = 4`, twist 0: `∅`: 6 (among them `ω₄` and `z₀₀τ`); `{(−1,−1),(0,0)}` ×4: 1; `{(−1,−1),(1,1)}` ×2: 1;
  `{(−1,0),(0,0)}` ×4: 1. Only `ω₄` has pole order `≤ 1` on all of `E`.
- `m = 4`, twist `−h`: `{(0,0)}` ×1: 1 (`τ`).
- `m = 5`, twist 0: `{(−1,−1),(1,1)}` ×2: 1; `{(−1,0),(0,−1)}` ×4: 1; `{(−1,0),(1,0)}` ×2: 1;
  `{(−1,−1),(−1,0),(−1,1),(0,0)}` ×4: 1. All have a pole of order 2 somewhere on `E`.
- `m = 6`, twist 0: 226 sections off the nodes in 23 orbits of characters (largest: 10 in the trivial character,
  6 in `{(−1,−1),(0,0)}`); 30 of them have pole order `≤ 2` on all of `E`, none has pole order `≤ 1`.
- Trivial character, `m = 6, 7, 8`: off the nodes 10, 10, 33; pole `≤ 2`: 10, 1, 13; pole `≤ 1`: 0, 1, 1;
  regular 0, 0, 1. (The form of degree 7 with at most simple poles is not explained yet; `ω₃ω₄` lies in another
  character.)

**Structure of the low-degree spaces** (`computer algebra / numerics only`; `scripts/more_forms.py`,
`data/more_forms.json`: exact numerators, orders at each triple point, restrictions to a tangent line).

- Nine of the sixteen quartics are `z_c·τ`, `c` any cell (`τ` of section 7; trivial character for `c` = centre):
  their restrictions to a tangent line coincide with that of `τ`. The others: five more in the trivial character
  (among them `ω₄`) and the two of the orbit `{(−1,−1),(1,1)}`, whose web is different (moving part of degree 4
  on a tangent line).
- Eight of the twelve quintics are `τ·θ_g`, where for a grid line `g = (P, M, Q)` with triple point `X_g`,
  `θ_g = z_P z_M z_Q·(X_g·w)/(ℓ_P ℓ_M ℓ_Q)` is a section of `Ω(h)` off the nodes whose "web" is the pencil of lines
  through `X_g` (the restriction to a tangent line is that of `τ` times `p + 1`, `u − p` or a constant). The scan
  at `(m, twist) = (1, +h)` finds exactly these eight sections of `Ω(h)`, one in the character of each grid line,
  and they are regular on `W` (84 sections for twist `+2h`). The four quintics of the orbit `{(−1,0),(0,−1)}` have a
  new web.
- Degree 7, twist `−h`: exactly one section off the nodes, in the character `{(±1,0),(0,±1),(0,0)}`: `τ·ω₃`.
- Degree 8, twist `−h`: 69 sections off the nodes in 10 orbits of characters (8 in the character `{centre}`, 4 in
  each of `{(±1,±1)}`, 3 in each of `{(±1,0)}, {(0,±1)}`, the rest in characters with three or five cells); 14 of
  them have pole order `≤ 3` on all of `E`, exactly one has pole order `≤ 2` (it is `ω₄·τ`), none has pole order
  `≤ 1`. Their orders at the individual triple points are not computed yet.
- Among these one-dimensional spaces only `ω₃` has a zero along exceptional curves; the others have orders
  `0, −1, −2` at the eight triple points (listed in the data file). So, among the differentials of degree `≤ 5`,
  Proposition 3.3 gives a half-space only for `ω₃`, and a twisted statement only for `τ`.

The uniform order `μ` of the table hides the distribution of poles over the eight triple points, which is what
Proposition 3.3 needs; `scripts/explicit_forms.py` and `scripts/more_forms.py` compute it point by point for
one-dimensional spaces.
Carlson's repository has the regular column for all characters up to `m = 13` and for the trivial character up to
`m = 22` (new regular tensors appear in degrees 20 and 24); its tables contain no twisted sections and no
pole-order data.

**Corollary** (`computer algebra / numerics only`, from Carlson's scan and section 3). For `m ≤ 13` there is no
non-zero regular section of `S^mΩ_W(−jh)`, `j ≥ 1`: multiplying by `z_c^j` would give a regular section of `S^mΩ_W`
vanishing on `R_c`, but the only regular sections are the powers of `ω₄`, which do not vanish on any `R_c`.

## 7. Explicit differentials and the curves they kill

Data: `data/explicit_forms.json` (numerators over `ℤ`, standard monomials). `sage-python scripts/explicit_forms.py`.

**7.1 The twisted quartic `τ`** (`computer algebra / numerics only` for uniqueness and for the exact orders;
the regularity of the explicit form is a finite symbolic identity checked by `verify_form`).
`τ = z₀₀·P₉(x; w)/∏_c ℓ_c²` with `P₉` of bidegree `(9, 4)`, 63 standard monomials, integer coefficients of absolute
value at most 38. It is the unique section of `S⁴Ω(−h)` over `V` minus the nodes (up to scalars; all 256 odd
characters). Its order along the exceptional curves is exactly `−1` over the triple points of types A and B and
exactly `−2` over those of type O. On the tangent line `b = pa − u` (chart `x₀ = 1`),

    P₉(1, a, ap − u; u, −p, 1) = (a² − 1)(b² − 1) · G(a, p, u),    b = ap − u,

with `G` of degree 5 in `a`; so modulo `x·w`, `P₉` is divisible by the four cell forms `ℓ_{(±1,0)}ℓ_{(0,±1)}`, and
`τ = z₀₀·P₅(x;w)/(x₀²·∏_{(±1,0),(0,±1)}ℓ_c·∏_{(±1,±1)}ℓ_c²)` with `P₅` of bidegree `(5, 4)`. Unlike the web of `ω₄`
(whose restriction to a tangent line is linear in `a`, which is why it is dual to a pencil of cubics), the web of
`τ` has five moving points on a general line; no first integral is known.

Why it exists: `z₀₀τ` is the element of the six-dimensional space of quartic differentials off the nodes that
vanishes on the 16 curves over the centre line; the restriction of that space to such a curve lands in a
five-dimensional space (`g(γ)(dγ/y)⁴` with `g` having at most simple poles at the four branch points).

**Theorem 7.2** (`written proof, unrefereed`, given 7.1). Let `C ⊂ W` be an irreducible curve of geometric genus
`≤ 1`, not exceptional and not over the centre line, with plane image `Γ` of degree `d`. If

    m_A + m_B + 2·m_O < d

then `Γ` is an integral curve of the plane 4-web `P₅(x; x×dx) = 0` or one of the four cell lines `ℓ_{(±1,0)}`,
`ℓ_{(0,±1)}`. This applies to every such curve that misses the 256 exceptional curves (`S1 = 0`), and to every
such curve with `2·S1 < d`.

*Proof.* Proposition 3.3 with `j = 1`, `p_A = p_B = 1`, `p_O = 2`, `T = {centre}`. ∎

**7.3 `ω₃`** (`computer algebra / numerics only` for the exactness of the orders; that the explicit form has at
least these orders is a finite symbolic identity checked by `verify_form`).
`ω₃ = z^T·P(x;w)/(∏_{c∈T}ℓ_c²·∏_{c∉T}ℓ_c)`, `T = {(±1,0),(0,±1)}`, `P` of bidegree `(5, 3)` with 18 monomials. Its
order along the exceptional curves is exactly `+1` over the two triple points of type A, `−1` over the two of
type B, `0` over the four of type O.

**Theorem 7.3** (`written proof, unrefereed`, given the orders). A curve of geometric genus 1 on `W` whose plane
image has `m_B < m_A` (genus 0: `m_B ≤ m_A`) lies over a cell line of `T` or over an integral curve of the plane
3-web `P(x; x×dx) = 0`. (Proposition 3.3 with `j = 0`, `p_A = −1`, `p_B = 1`, `p_O = 0`.)

Consistency: the line `x₁ = 0` under the 64 conics has `(m_A, m_B, m_O) = (1, 0, 2)`; it must be an integral curve
of the 3-web, and it is. Theorem 7.2 says nothing about it (`1 + 0 + 4 > 1`).

**Corollary 7.4** (products). For integers `a ≥ 0`, `b ≥ 1`, `ω₃^a τ^b` is a section of `S^{3a+4b}Ω(−bh)` with pole
orders `(b − a, b + a, 2b)` at the types (A, B, O). So a curve of genus `≤ 1` with
`(1 − t)·m_A + (1 + t)·m_B + 2·m_O < d` for some rational `t ≥ 0` lies over an integral curve of one of the two
webs (or over a cell line). With Theorem 7.7 below this adds nothing to 7.2 for genus 1.

**7.5 The web of `ω₃` has a rational first integral** (`written proof, unrefereed`; every identity is checked by
`scripts/omega3_web.py` and `scripts/omega3_leaves.py`). In the chart `x₀ = 1`, `(a, b) = (x₁, x₂)`, on the
tangent line `b = pa − u`:

    P(1, a, ap − u; u, −p, 1) = (a² − 1)(b² − 1)·M₃,     M₃ = a·p(1 − p²) + u(u² − 1).

`M₃` is the restriction of `x₀w₀³ + x₁w₁³ + x₂w₂³`, so modulo `x·w` the numerator is that cubic times the four cell
forms of `T`, and `ω₃` has the closed form

    ω₃ = (x₀w₀³ + x₁w₁³ + x₂w₂³) / ( z_{(1,0)} z_{(−1,0)} z_{(0,1)} z_{(0,−1)} · x₀ · ∏_{(±1,±1)} ℓ_c ),    w = x × dx.

Like the web of `ω₄` and unlike that of `τ`, this web is linear in the point of tangency: it is the dual of a
foliation of the dual plane, `p(p² − 1) du = u(u² − 1) dp`, which is separable. With

    κ₃ = p²(u² − 1) / (u²(p² − 1)):      ∂κ₃/∂p + a·∂κ₃/∂u = −2p·M₃ / (u³(p² − 1)²),

`κ₃` is constant along every integral curve that is not a line (the argument of Carlson's Proposition 5.5). In
the coordinates `(c₀ : c₁ : c₂) = (u : −p : 1)` of the dual plane the level `κ₃ = λ` is the quartic

    Q_λ : (1 − λ) c₀²c₁² − c₁²c₂² + λ c₀²c₂² = 0,

the image of the conic `K_λ : Y₀² = λY₁² + (1 − λ)Y₂²` under `c_i = 1/Y_i`; it has nodes at the three coordinate
points, passes through the grid points `(1:0:0)` and `(1:±1:±1)` for every `λ` (and through no other grid
point unless `λ ∈ {0, 1}`), and is irreducible for `λ ∉ {0, 1, ∞}`. Its dual curve is

    Γ_λ = { (Y₀³ : −λY₁³ : −(1 − λ)Y₂³) : Y ∈ K_λ },   a rational sextic.

The lines that are integral curves are the nine cell lines and `x₁ = 0`, `x₂ = 0`, `x₁ = ±x₂` (the script solves
for all lines `b = pa − u`, the vertical lines and the line at infinity).

**Lemma 7.6** (`written proof, unrefereed`). For `λ ∉ {0, 1, ∞}` every irreducible component of the preimage of
`Γ_λ` in `W` has geometric genus at least 5.

*Proof.* On `K_λ ≅ ℙ¹` the cell forms of `(±1, 0)` are `Y₀³ ∓ λY₁³ = ∏_{μ³ = ±λ}(Y₀ − μY₁)`. The line `Y₀ = μY₁` meets
`K_λ` where `(μ² − λ)Y₁² = (1 − λ)Y₂²`: two distinct points, because `λ ≠ 1` and `μ² ≠ λ` (otherwise `μ³ = ±λ`
gives `μ = ±1`, `λ = 1`). `Y₁ ≠ 0` at these points, so the six lines give twelve distinct points, and at each of
them one of the two forms vanishes to order exactly 1. So the cover of `K_λ` has `b ≥ 12` branch points and, by
Carlson's Lemma 6.1, genus `1 + 2^{r−2}(b − 4) ≥ 5`. (The script finds `b = 42` for every `λ ∉ {0, 1}`: six simple
zeros for each of the four cells `(±1,0), (0,±1)`, four simple and one double for each cell `(±1,±1)`, two triple
zeros for the centre.) ∎

**Theorem 7.7** (`written proof, unrefereed`; depends on the orders of `ω₃` in 7.3, on 7.5, 7.6, and on the genera
over lines in Carlson's Proposition 6.2 and the line census of `surfaces/invariants/REPORT.md`).

1. Every irreducible curve of geometric genus 1 on `W` satisfies `m_B ≥ m_A`.
2. The irreducible curves of geometric genus 0 on `W`, not exceptional, with `m_B ≤ m_A` are the 128 conics.

*Proof.* If `m_B < m_A` (resp. `≤`), Theorem 7.3 puts `Γ` among the thirteen lines of 7.5 or the sextics `Γ_λ`.
Over `Γ_λ` the genus is at least 5. Over the lines (Carlson's Lemma 6.1 and Proposition 6.2): genus 17 over the
four cell lines `(±1,0), (0,±1)`, genus 5 over the four cell lines `(±1,±1)`, genus 0 over `x₁ = 0` and `x₂ = 0`
(the 128 conics, with `(m_A, m_B) = (1, 0)`), genus 1 over the centre line, for which `m_A = m_B = 2`, and genus 5
over `x₁ = ±x₂`: on `x₁ = x₂` the cell forms are `x₀ + (i + j)x₁`, with zeros at five points and parity vectors of
weights 1, 2, 3, 2, 1 whose only relation is that their sum is the all-ones vector, so `b = 5`, `r = 4` and the
genus is `1 + 4·(5 − 4) = 5`. ∎

Part 2 is contained in Carlson's theorem; it is a second proof for this half-space, with a different web. Part 1
is new. It is not symmetric: no section with the roles of A and B exchanged exists in degree 3.

**7.8 What is missing for `τ`.** The algebraic integral curves of the web of `τ` are not classified; its only
integral lines of the form `b = pa − u` are cell lines, and Carlson's two conics are not integral curves
(`scripts/explicit_forms.py`). Two routes: (i) a curve killed by two independent sections lies in their resultant
locus; (ii) on a curve of genus 1 missing the nodes every differential off the nodes restricts to a constant
multiple of `dz^m`, so along a leaf of the web of `τ` the functions `η_i/ω₄` (`η_i` the other quartic differentials
off the nodes) are constant: the leaf lies in the zero locus of `d(η_i/ω₄)` on the web surface, an explicit plane
curve after one resultant (degrees about 30 in `(a, b)` and 11 in the slope; not run here). Route (ii) would give
a proof that every curve of genus ≤ 1 meets the exceptional curves (G1-E) without Miyaoka and without Magma.

**7.9 Where the forms come from.** Both first integrals live on the dual plane, where the nine cell lines are the
nine grid points: `ω₄` is dual to the pencil of cubics through the nine points (Carlson), `ω₃` to the pencil of
quartics through `(1:±1:±1)` with nodes at the three coordinate points, equivalently to the
pencil of lines through `(1:1:1)` in the coordinates `(1/c₀² : 1/c₁² : 1/c₂²)`. This suggests looking for further
differentials among pencils of curves in the dual plane with assigned multiplicities at the grid points; it is
not pursued here.

## 8. Line (b): what `ω₄` alone says about genus 1

Carlson's repository already settles the main question (round 17, `GENUS1_BOUND.md`, statements G1-1 to G1-3): on
a curve of genus 1 that is not over a leaf, the divisor of `ω₄` on the normalisation of the plane image is `−2`
times the branch divisor, this is equivalent to Riemann–Hurwitz, and a model surface with the same local structure
carries such curves in every degree; so `ω₄` alone bounds nothing. I agree. My own local computation
(`scripts/omega4_local.py`, exact; `computer algebra / numerics only`) gives the normal forms and these
consequences (`written proof, unrefereed`) for a curve `C` of genus 1 not over a leaf of the web of `ω₄`, with
`ν : C̃ → W` and `Γ̃` the normalisation of `Γ`:

1. `ν` is an immersion and is nowhere tangent to the web; over the complement of the nine lines `Γ` has only
   smooth branches.
2. At a point of exactly one cell line `L_c`, every branch of `Γ` is smooth and tangent to `L_c` with even
   contact; `C̃ → Γ̃` is unramified there. (Upstairs `ω₄ = ds²(α dw² + β ds²)` on `R_c`, `c ≠` centre, and `β ds⁴` on
   `R₀₀`, with `α, β` rational functions of `s` without zeros or poles off the special points; a transversal
   crossing of `L_c`, or a singular branch, lifts to a curve tangent to `ds = 0`, where `ω₄` vanishes.)
3. At a double point `L_c ∩ L_{c'}` (upstairs `ω₄ = c·dw₁²dw₂²` with `c = 2` at eight of them and `c = −4` at the four
   points `(1:±1:±1)`): a branch is
   either smooth and transversal to both lines (ramified), or of multiplicity 2 with contact 2 with both lines
   (unramified).
4. At a triple point: `ω₄ = c₀(s) dt⁴` on `E_x`, so `C` crosses `E_x` transversally, at points with `c₀ ≠ 0`. Hence
   the number `r` of branch points of `D_Z → D` in 5.5 **equals** `N1 = 128·S1`, each branch of `Γ` at a triple
   point has multiplicity 1 (ramified) or 2 (unramified), `m_P = b_P + 2u_P`, and the tangent of a branch avoids the
   zeros of `c₀`. At the six triple points of types A and O, `c₀ = const·(s² − 1)²` (`s² = ℓ_Q/ℓ_P`): the excluded
   direction is the line `ℓ_P = ℓ_Q`, i.e. `x₁ = 0` or `x₂ = 0`; at the two of type B, `c₀ = −(s⁴ + 4s² + 1)/2`: the
   excluded directions are Carlson's four lines `x₁ ± x₂ = ±√3 x₀`.
5. So `C̃ → Γ̃` is branched exactly over the smooth transversal branches at the 20 multiple points: none if `Γ̃`
   has genus 1, four if it is rational.

These agree with the "local table" used in Carlson's repository for its quartic and quintic case lists. They
restrict the search of section 9 but give no bound.

## 9. The finite problem, and how far twisted differentials cut it

**9.1 The surviving region** (`scripts/survivors.py`, exact). 2216 pairs `(d, S1)` survive the three
inequalities, 2167 of them with `d ≥ 6`. For `d = 6..12` the surviving `S1` are `[2,17]`, `[3,19]`, `[5,21]`,
`[6,23]`, `[7,25]`, `[8,26]`, `[9,28]`; for `d = 20`: `[19, 39]`; `d = 40`: `[42, 63]`; `d = 80`: `[89, 105]`;
`d = 120`: `[136, 143]`; `d = 150, 151, 152`: `S1 = 171, 172, 173`. So the survivors have `0.33 ≤ S1/d ≤ 2.83`, and
`S1/d → 1.14` at the top. In every survivor the multiplicities are close to equidistributed over the eight triple
points (otherwise `S2` grows and `F_{Z'}` fails).

**9.2 What a section can remove.** By Proposition 3.3 a section with twist `−jh` and poles of order `p` on `E` kills
the curves with `p·S1 < j·d`. The script counts the degrees `d ≥ 6` that keep a survivor after removing all pairs
with `S1/d < j/p`: 147 degrees for `j/p ≤ 1`; 113 (`d ≤ 118`) for `j/p = 6/5`; 43 (`d ≤ 48`) for `3/2`; 14
(`d ≤ 19`) for `2`; none for `j/p > 3` (indeed `S1 ≤ 3d` always). With unequal poles the relevant number is the
mean pole order over the eight triple points, because survivors are nearly equidistributed: `τ` has mean pole 3/2
and `j = 1`, so it reaches `S1/d < 2/3` on equidistributed curves.

Riemann–Roch guarantees sections with `j/p ≥ 3` only at `m ≥ 63` (`p = 0`, `j = 1`) or `m ≥ 75` (`j = 3, p = 1`);
with `j/p = 1` at `m ≥ 39` (`j = p = 3`). These degrees are out of reach of direct linear algebra (about `m⁴/8`
unknowns per character). But low-degree sections exist far below the Riemann–Roch range (`ω₄` at 4 instead of 47,
`τ` at 4 instead of 10, the regular tensors of degrees 20 and 24 in Carlson's repository), so the realistic plan
is a scan, not a count: see "Next", items 1 and 2.

**9.3 Other smooth models do not help in the symmetric case** (`written proof, unrefereed`; computed by hand,
not scripted). Blowing up `Z` only over `k` of the triple points, or taking the double cover branched over the
nodes of `s` triple points (5.3) and resolving the rest, gives inequalities interpolating between `F_W`, `F_Z`
and `F_{Z'}`; for equidistributed multiplicities and `S1/d` near `4 − 2√2` the intermediate ones are weaker than
the two extremes. For unequal multiplicities they can be stronger, but those cases are already excluded.

**9.4 Organising the finite search.** Degree by degree, the branch-mask census of the earlier attack
(`prior/heights/REPORT.md`, items C10–C14: all curves of genus ≤ 1 over plane curves of degree ≤ 3, unrefereed) and
the case lists of Carlson's repository (degrees 4 and 5, Magma) enumerate: the genus of `Γ̃` (0 with four ramified
branches, or 1 with none), the positions and types of the branches at the 20 multiple points (section 8), and the
tangency pattern on the nine lines; each case is a zero-dimensional or empty polynomial system. The number of
cases grows quickly (48 classes at `d = 5` after symmetry), and the systems have about `3d` unknowns; I do not
believe this is feasible beyond `d ≈ 7`. For the full range the only workable route I see is differential:

- (i) explicit sections with small poles, first integrals where they exist (as in 7.5 to 7.7) and resultants
  otherwise (routes of 7.8), extended by a scan for further
  twisted sections with point-by-point pole orders in degrees 6 to 12;
- (ii) for the remaining band around `S1/d ≈ 1.14`: the regular tensors of degrees 20 and 24 of Carlson's
  repository and the rank condition (a regular tensor restricts to a constant multiple of `dz^m`), with the degree
  bound to make the elimination finite, as planned there (`G1C.md` §10.4); cost unknown.

## 10. Statements for Lean

Finite or polynomial, formalisable now (none is formalised):

1. Arrangement: among the 9 cells exactly 8 collinear triples and 12 remaining pairs; no four collinear; two grid
   lines share at most one cell; the centre is the middle cell of 4 grid lines, each cell `(±1,0)`, `(0,±1)` of one,
   the cells `(±1,±1)` of none (`decide`).
2. Arithmetic of invariants: `256·13 − 128·30 + 64·12 + 32·8 = 512`; `(576 + 768)/12 = 112`; `(1152 + 768)/12 = 160`.
3. Polynomial identities in `m, n`: the closed forms of 2.2 and 2.4 for `(K², c₂) = (576, 768)` and `(1152, 768)`;
   `½[χ_Z(m) + 64(−1)^m(m+1)] = χ_W(m) + 256·μ(m)`.
4. `cond(m, p)` as a finite sum; `cond(2, 0) = 3`, `cond(2, −1) = 8`, `cond(47, 0) = 11256`; `LB(47, 0, 0) = 8448`,
   `LB(46, 0, 0) = −1968`; the thresholds of the table in 2.5 (bounded quantifiers).
5. G1-Z, algebra: if `z_P² + z_Q² = 2 z_M²` then `(z_P + i z_Q)(z_P − i z_Q) = 2 z_M²`; with
   `z_P = ξ₁² + ξ₂²`, `z_Q = −i(ξ₁² − ξ₂²)`, `z_M = √2 ξ₁ξ₂`: the cone equation, and `z_P + i z_Q = 2ξ₁²` (`ring`).
6. Degree bound: for all integers `d ≥ 153` and `0 ≤ S1 ≤ 3d`, one of the three quadratics `F_W, F_Z, F_{Z'}` (with
   `S2 = S1²/8`) is negative at some rational `α ∈ [0, 1]` (the certificate of `G1B_NOTE.md` §5 for `d ≥ 154` plus
   a finite check at 153); the table `D(0..12)`.
7. `ω₄`, `τ`, `ω₃`: the divisibility statements of (L) and (N) for the explicit numerators are polynomial
   identities in three variables (the expansions in `scripts/explicit_forms.py`, `verify_form`); the
   factorisation `P₉(1, a, ap − u; u, −p, 1) = (a² − 1)((ap − u)² − 1)·G`.
8. Proposition 3.3 as a statement about degrees of line bundles is not finite; its numerical core
   (`(n/2)(Σ p_P m_P − j d) < 0 ⟺ Σ p_P m_P < j d`) is trivial.

9. Section 7.5: the identity `∂κ₃/∂p + a ∂κ₃/∂u = −2p·M₃/(u³(p²−1)²)` cleared of denominators; the conic `K_λ` maps
   into the quartic `Q_λ` under `c_i = 1/Y_i`; the tangent line of `Q_λ` at that point is
   `(Y₀³ : −λY₁³ : −(1−λ)Y₂³)`; Lemma 7.6 (the twelve points are distinct for `λ ≠ 0, 1`).

`lean/Statements.lean.draft` contains items 1, 2, 5, the closed form of 2.2 for `W` and the first two identities of item 9
as Lean 4 statements with intended proofs by `decide`/`ring`; they were **not compiled** (this track does not run
`lake`).

## 11. Outputs of the checks

`sage-python scripts/g1z_check.py`:

    (b) phi_g * conj(phi_g) = 2 z_M^2 modulo the quadrics: 8/8 grid lines
    (a) 256 nodes enumerated over Q(zeta_8); Jacobian rank 5 at each
    (c) factors of the other grid lines at the nodes: 1536 units, 256 of the form 2 z_M^2/unit
        control: rank 6 at a random smooth point over F_10007
    (b) local chart: z_P + i z_Q = 2 xi1^2, an odd-order vanishing along one ruling: odd class at every node
    RESULT: (1/2) div F has odd local class at all 256 nodes and F = unit * square on the smooth locus

`sage-python scripts/explicit_forms.py` (extract):

    1. omega_4 recovered: regular space of (m,n,T)=(4,0,{}) is spanned by Carlson's form; scalar 1
       sections off the nodes, trivial character, m=4: dimension 6 (over Q)
    2. order of tau along the exceptional curves: -1 over (0:1:0), (0:0:1), (0:1:1), (0:1:-1); -2 over the other four
       F_tau(a,p,u) = (a - 1)(a + 1)(-a p + u - 1)(-a p + u + 1) * G,  G of degree 5 in a
    3. orders of omega_3: +1 over (0:1:0), (0:0:1); -1 over (0:1:1), (0:1:-1); 0 over the other four
    4. P9 modulo (x.w, l_(1,0) l_(-1,0) l_(0,1) l_(0,-1)) = 0
    5. lines b = p a - u that are integral curves, as points (p, u):
       tau:     (+-1, +-1), (0, +-1)                                   (cell lines only)
       omega_3: (+-1, +-1), (+-1, 0), (0, +-1), (0, 0)
       omega_4: (+-1, +-1), (0, +-1), (0, 0), (+-1, +-sqrt 3)          (Carlson's Lemma 5.2)
       Carlson's conics 4(a^2 -+ ab + b^2) = 3: integral for omega_4, not for tau, not for omega_3

`sage-python scripts/omega3_leaves.py` (extract):

    1. x(t) = (Y0^3 : -lam Y1^3 : -(1-lam) Y2^3) on the conic is an integral curve of the web of omega_3
       and x(t) is the tangent line of Q_lam at c(t) = (Y1 Y2 : Y0 Y2 : Y0 Y1)
    2. special values of lam: roots of 2 irreducible polynomials of degrees [1, 1]   (lam = 2, lam = -1)
       b = 42 at lam = 2, at lam = -1 and at the generic control value lam = 2/7
    3. vertical lines a = a0 are integral curves iff a0 (a0 - 1)^2 (a0 + 1)^2 = 0; the line at infinity is one

`sage-python scripts/omega4_local.py`: orders `[0, 1, 0, 1, 2]` of the coefficients of `dw^k ds^(4-k)` on the eight
lines other than the centre line and `[0, -, 2, 1, 4]` on the centre line; the twelve constants of 8.3; orders
`[0, 1, 2, 3, 4]` in `t` on the exceptional curves and the functions `c0(s)` of 8.4.

`python3 scripts/survivors.py`: `largest surviving d: real S2 = S1^2/8: 152; integer S2: 152`,
`D(0..12) = [4, 5, 6, 7, 7, 8, 9, 10, 11, 12, 12, 13, 14]`, 2216 surviving pairs.

## 12. Reproduction

Tools: `tools/README.md` (`sage-python` = Sage 10.10's Python; `python3` = the repository environment with no
extra packages needed for the two pure-Python scripts). From the repository root:

    python3 nine/genus-one/scripts/rr_numbers.py                      # section 2, 1 s
    python3 nine/genus-one/scripts/survivors.py                       # sections 5.5, 9.1, 9.2; 10 s
    sage-python nine/genus-one/scripts/modlin.py                      # self-test of the linear algebra
    sage-python nine/genus-one/scripts/g1z_check.py                   # section 5.4
    sage-python nine/genus-one/scripts/explicit_forms.py              # sections 4.1, 7; about 2 minutes
    sage-python nine/genus-one/scripts/omega3_web.py                  # section 7.5 (needs data/explicit_forms.json)
    sage-python nine/genus-one/scripts/omega3_leaves.py               # sections 7.5, 7.6; under a minute
    sage-python nine/genus-one/scripts/more_forms.py                  # section 6, structure; about 5 minutes
    sage-python nine/genus-one/scripts/omega4_local.py                # section 8
    sage-python nine/genus-one/scripts/scan.py M N [--trivial]        # sections 4, 6: degree M, twist N*h

Running times of the scans on a loaded machine, all 51 orbits: `m ≤ 5` under 90 s; `m = 6` about 3 minutes per
twist; `m = 7` 6 minutes; `m = 8` 17 minutes (run as three jobs with `--orbits 0:17`, `17:34`, `34:51`); trivial
character `m = 8`: 45 s. Memory stays below 1 GB. Sample points come from a fixed seed, so the outputs are reproducible.

## 13. Next (by expected value)

1. **Pole vectors and twisted sections in degrees 6 to 10.** Extend the scan so that every section off the nodes
   comes with its order at each of the eight triple points separately (now done only for one-dimensional spaces):
   first for the 69 twisted sections of degree 8 and the 226 untwisted ones of degree 6, then twists `−h, −2h` in
   degrees 9 and 10 (about 5000 unknowns per character; several jobs of 20 to 30 minutes). In a space of dimension
   `> 1` the right object is the filtration by the vector of orders, i.e. the dimensions for all vectors
   `(μ_A, μ_B, μ_O)`; the engine already accepts orders per triple point (`mu_by_line`). Each new section adds a half-space of killed
   curves in the space of `(d; m_P)`; products add the convex combinations (7.4). Target: a section with twist `−h`
   whose mean pole order is below `0.87` (then the band `S1/d ≈ 1.14` is reached).
2. **Resultants for the region already killed by `τ`** (7.8): (a) `Res(τ, ω₃)` on the region `m_B < m_A`,
   `m_A + m_B + 2m_O < d`; (b) for `S1 = 0`: constancy of `η_i/ω₄` along the web of `τ`. Each is one bivariate
   resultant and factorisation over `ℚ` (Singular or Sage; estimated minutes to an hour, memory to be watched).
   Result: an independent, Magma-free proof that every curve of genus ≤ 1 meets the exceptional curves, and the
   pairs `(6,2)`, `(7,3)` removed from the list of survivors.
3. **Algebraic leaves of the web of `τ`:** conics first (its only integral lines are cell lines); look for a
   description through the dual plane (five moving points per line). The same for the two new webs of section 6
   (the quartic of the orbit `{(−1,−1),(1,1)}`, the quintic of the orbit `{(−1,0),(0,−1)}`).
3a. **Dual-plane pencils as a source of differentials** (7.9): `ω₄` and `ω₃` both come from pencils of curves
   through the grid points; a search over pencils (degree, multiplicities at the nine points and at the coordinate
   points) is cheap and each pencil with a regular or mildly polar lift gives a web with a first integral, hence a
   complete answer in the region it kills, as in Theorem 7.7.
4. **Explain the degree-7 form** with at most simple poles (trivial character) and the degree-5 forms; compute
   their pole vectors.
5. **The band `S1/d ≈ 1.14`:** reproduce Carlson's regular tensor `η₂₀` with this engine (16881 unknowns in his
   chart; here about 100000 before symmetry reduction, so the `D₄`-isotypic reduction must be implemented first),
   then the rank condition on curves with the local structure of section 8.
6. **Referee** of this report by another model family, in particular 2.5 (the vanishing of `H²`), (N) in 3.2,
   Proposition 3.3 and the orders in 7.1 and 7.3.

Larger jobs for the orchestrator to place: the scans of item 1 for `m = 9, 10` (several jobs of 20 to 30 minutes,
under 1 GB each); the resultants of item 2 if they exceed 30 minutes.
