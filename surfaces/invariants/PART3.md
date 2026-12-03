# Invariants, part 3: the last bigness route, the hourglass product-quotient, negative curves

Follow-up to `PART2.md` §3. Names as in `NAMES.md`. X̃_A is the minimal resolution, Exc its exceptional
locus. `7f` is the hourglass, which `exotic/REPORT.md` shows is birational to (H₁ × H₂)/G, with
g(H_i) = 9, G ≅ C₄ × C₂ × C₂, and singularities 24 A₁ and 16 points of type 1/4(1,1)
(refereed: `reviews/hourglass-product/REPORT.md`).

> **Revised after the referee's report** (`reviews/surfaces-invariants-part3/REPORT.md`). Changed:
> - the table of §2 is the catalogue of the conics in P⁶, not of all known smooth rational curves: the
>   (−6)-curves on `7g` and the (−10)-curves on `7d` are added, and the full catalogue of known curves of
>   genus ≤ 1 is in `PART4.md` §3;
> - the index-two lemma of §1.3 is stated for the diagonal cyclic subgroup with an element exchanging its
>   eigenlines, and the scan conclusions use exact ratios;
> - the product maps quasi-étale onto the quotient, N₁ counts normalisation places, K·C is the canonical
>   degree, and the degree bound holds for fibres as well;
> - on `7h` the missing 24 is necessary only when all the specified singularities are retained;
> - failure of the sufficient tests leaves bigness open.

## Outcome

1. **Local invariants of cyclic quotient singularities, exactly.** The extension codimension ℏ⁰ and the
   local term h¹ = (c₂ − c₁²)(y)/6 − ℏ⁰ of Asega–De Oliveira–Weiss come from a toric formula (§1.1).
   - It reproduces the three published values exactly: ℏ⁰(A₁) = 11/108 (BTVA), ℏ⁰(A₂) = 29/216
     (De Oliveira–Weiss) and h¹(A₅) = 106819/132300 (ADW, as quoted in arXiv:2609.27625).
   - New values: ℏ⁰(1/4(1,1)) = **81/200**, so h¹(1/4(1,1)) = **4/75**. Also h¹ = 1/12, 1/27 and 4/147
     for 1/3(1,1), 1/5(1,1) and 1/6(1,1), and 2177/10800, 1889/5400 and 8/75 for the chains [4,2],
     [2,4,2] and [4,4].
   - The referee of `PART2.md` derived the scalar case independently. Their closed form
     ℏ⁰(1/r(1,1)) = (r−1)²/(2r) − (r−2)/3 − 4/(3(r+1)²) reproduces all five scalar values here exactly
     for r = 2…6.
   - *(written proof of the formula, unrefereed; exact computer algebra; scalar values confirmed by
     two independent derivations)*
2. **The quotient-singularity criterion fails on the hourglass product-quotient model.** On
   X′ = (H₁ × H₂)/G the criterion needs Σ_y h¹(y) > 64/6 ≈ 10.67. The singularities give
   24·4/27 + 16·4/75 = 992/225 ≈ 4.41.

   Equivalently, the orbifold c₁² − c₂ of X′ is 16, against 6Σℏ⁰ ≈ 53.5. *(exact computation +
   PART2 Lemma 3.1, unrefereed)*
3. **No contraction model of a seven-square surface can satisfy it** — within the range checked. For
   eight squares the same holds for the cyclic models.
   - **Which curves can be contracted.** On X̃_A every smooth rational curve is a node curve
     (C² = −2, pairwise disjoint) or has C² ≤ −4, because there are no lines.
   - **Which singularities can occur.** So the strings contracted to cyclic quotient points are
     "admissible": entries 2 or ≥ 4, no two adjacent 2s. With no (−3)-curves, every star-shaped
     quotient graph of type (2,3,3), (2,3,4) or (2,3,5) is impossible: each needs an arm [3] or [2,2].
     The only non-cyclic quotient points are the dihedral stars ⟨b; [2]; [2]; c⟩ with b ≥ 4.
   - **The ratio.** Over all 4,608 admissible strings scanned (length ≤ 5 with entries in
     {2,4,5,6,8,12}, and length 6 with entries in {2,4,5}), the ratio h¹/(3c₂ − c₁²) is at most
     8/243, attained by the node itself.

     For the 304 dihedral stars scanned (b ∈ {4,5,6,8}, third arm of length ≤ 3 with entries in
     {2,4,5,6}), the index-2 cyclic cover gives h¹ ≤ (c₂ − c₁²)/6 − ℏ⁰(cover)/2. The ratio is then at
     most 35020/874503 ≈ 0.04005, attained by ⟨4; 2, 2, 2⟩ (a (−4)-curve with three node curves).
   - **The budget.** Miyaoka's orbifold BMY inequality caps Σ(3c₂ − c₁²)(y) at 3c₂ − c₁² of X̃_A,
     which is 224 for k = 7 and 640 for k = 8.
   - **Result.**
     - For k = 7, Σh¹ ≤ 224·35020/874503 ≈ 8.97 < 32/3, so the criterion fails for every such model.
     - For k = 8 and cyclic points only, Σh¹ ≤ 640·8/243 < 64/3.
     - Among the eight-cell point types in the scan (entries 2 or even ≥ 6), only ⟨6; 2, 2, 2⟩
       exceeds the ratio 1/30. Each such point adds at most 23365/529254 to the budget bound, so the
       criterion fails with up to five of them.
   - **What is not covered.** Strings and stars outside the scanned ranges, eight-square models with
     six or more ⟨6; 2, 2, 2⟩ points, and models whose minimal resolution blows up X̃_A. Quasi-étale
     covers are a different matter: the smooth 96-node double cover of `8a` passes (referee of
     `PART2.md`).
   - *(written proof from published inequalities + exact scan; refereed within the scanned ranges)*
4. **What the product structure gives on `7f`.**
   - **Explicit bound** *(written proof, refereed)*. K·C ≤ 4g − 4 + N₁ for every curve C ⊄ Exc of
     geometric genus g, including curves in fibres of the two isotrivial fibrations.
     - N₁ is the number of places of the normalisation lying over the 40 exceptional curves; distinct
       branches through one point count separately.
     - K·C is the canonical degree, i.e. the degree of the canonical image of C in P⁶.
     - The proof is Riemann–Hurwitz on the product (P1′). For curves transverse to both fibrations it
       is also the intermediate inequality in the proof of Grivaux–Restrepo–Rousseau, Prop. 4.2.
   - **Bounded-incidence finiteness.** For each N there are only finitely many curves of genus ≤ 1
     with N₁ ≤ N.
   - **Ramified places.** By Riemann–Hurwitz on H₁ × H₂, a rational curve has at least 4 ramified
     places over the 40 singular points of X′ (at least 6 if all are at nodes), and an elliptic curve
     has at least 2.
   - **Not proved:** that `7f` has only finitely many curves of genus ≤ 1.
     - The product structure gives exactly (K − E − F)·C ≤ 4g − 4.
     - K − E − F is not pseudo-effective, since K·(K − E − F) = 16 − 32 = −16 < 0 with K nef. So the
       inequality bounds nothing without control of N₁.
     - The same fact kills Grivaux–Restrepo–Rousseau's sufficient condition, bigness of K − E − F.
     - The quotient-singularity criterion fails (item 2).
     - Bigness of Ω_X̃ is one sufficient route to finiteness. The failure of these sufficient tests
       leaves open both bigness and other routes. (`PART4.md` §2: H⁰(X̃_7f, S^mΩ) = 0 for m ≤ 15.)
   - The G-invariant forms p₁*K^a ⊗ p₂*K^b have explicit poles along the exceptional curves (§1.4):
     at most m/2 along node curves and 3m/4 along the (−4)-curves, for a form of degree m.
5. **Conics in P⁶ on every seven-square surface** (`negative_curves.json`), plus the known
   higher-degree smooth rational curves.
   - The conics of the canonical model are smooth rational (−4)-curves: 32 to 88 per surface. They lie
     over the lines with n = 3, and on `7f` and `7h` also over the conic Q−.
   - The census also gives smooth rational curves of higher degree: 16 (−6)-curves on `7g` (K·C = 4)
     and 16 (−10)-curves on `7d` (K·C = 8). Both are nodal on the canonical model and smooth on the
     resolution. All known curves of genus ≤ 1 are catalogued in `PART4.md` §3.
   - On `7h` the 32 lifts of Q− are again (−4)-curves avoiding the nodes. Their intersection graph is
     the same bipartite 6-regular Cayley graph as on `7f`.
   - For an unmixed product-quotient model with small diagonal action and minimal resolution X̃₇,
     Σ(2c₂ − c₁²)(y) = 144 over its singular points. `7f` meets this exactly (24·3 + 16·9/2). For
     `7h` the 16 nodes and 16 disjoint conics give only 120: a model retaining exactly these
     singularities is not such a product quotient. Models with other exceptional configurations are
     not excluded. *(written proof + exact computation, refereed)*
6. **The referee's own unrefereed computations in the `PART2.md` review: I agree with both** (§1.5).
   - The scalar contractions: same values by an independent method.
   - The eight-square sign quotients: every step checked, including the local bound
     ℏ⁰ ≥ ℏ⁰(A₁)/e and the identity d·s₂^orb = −128 − 4#F.
7. Task 3 (canonical models of the involution quotients) was not done.

## 1. Local invariants and the bigness criteria

### 1.1 The toric formula

Let y = C²/μ_r act by (ζ, ζ^q), with minimal resolution Ũ → U given by the toric fan of the
Hirzebruch–Jung string. Write a symmetric differential of degree m on U ∖ 0 in the form

  x^{e₁} y^{e₂} · F(ξ, η),   with ξ = dlog x, η = dlog y,

where F is a binary form of degree m and e lies in the invariant lattice M = {e₁ + q e₂ ≡ 0 mod r}.

Along the toric divisor of a ray v, the form is holomorphic iff (v₂ξ − v₁η)^{m − ⟨e,v⟩} divides F. The
proof expands F in dlog of the chart coordinates; the coefficient of (dlog U)^i must vanish to order
i in U. The axes give the conditions for C² ∖ 0, and the exceptional rays those for Ũ.

Hence, weight by weight, the codimension of the extendable forms is

  min( max(0, m + 1 − a_m(e)), b_m(e) ),

with a_m(e) = Σ_{axes} max(0, m − ⟨e,v⟩) and b_m(e) = Σ_{exc. rays} max(0, m − ⟨e,v⟩).

Summing over M (index r in Z²) gives ℏ⁰(y, m) = (m³/r)·∫_{t ≥ 0} min(max(0, 1 − a(t)), b(t)) dt + O(m²).
The integrand is piecewise linear, so `local_invariants.py` integrates it exactly by clipping polygons
in rational arithmetic. Lattice sums at moderate m approach the same values.

The local Chern numbers are Blache's:
- c₂(y) = e(E) − 1/r;
- c₁²(y) = (Σ a_i E_i)², where a_i are the discrepancies.

| singularity | ℏ⁰ | (c₂ − c₁²)/6 | h¹ = (c₂ − c₁²)/6 − ℏ⁰ | 3c₂ − c₁² | h¹/(3c₂ − c₁²) |
|---|---|---|---|---|---|
| A₁ = 1/2(1,1) | 11/108 ✓ | 1/4 | 4/27 ✓ | 9/2 | 8/243 = 0.0329 |
| A₂ | 29/216 ✓ | 4/9 | 67/216 ✓ | 8 | 0.0388 |
| A₃ | 809/5400 | 5/8 | 1283/2700 | 45/4 | 0.0422 |
| A₅ | 10903/66150 | 35/36 | 106819/132300 ✓ | 35/2 | 0.0461 |
| 1/3(1,1) | 1/4 | 1/3 | 1/12 | 16/3 | 0.0156 |
| **1/4(1,1)** | **81/200** | 11/24 | **4/75** | 25/4 | 0.0085 |
| 1/5(1,1) | 76/135 | 3/5 | 1/27 | 36/5 | 0.0051 |
| 1/6(1,1) | 425/588 | 3/4 | 4/147 | 49/6 | 0.0033 |
| [3,2] = 1/5(1,2) | 973/3240 | 8/15 | 151/648 | — | 0.0265 |
| [4,2] = 1/7(1,2) | 5023/10800 | 2/3 | 2177/10800 | — | 0.0208 |
| [2,4,2] = 1/12(1,7) | 709/1350 | 7/8 | 1889/5400 | — | 0.0267 |
| [4,4] = 1/15(1,4) | 62/75 | 14/15 | 8/75 | — | 0.0093 |

✓ marks agreement with a published value: BTVA Prop. 3.3/3.7 (A₁), De Oliveira–Weiss Prop. 2.1 (A₂),
and Asega–De Oliveira–Weiss via Xu, arXiv:2609.27625 (4.1) (A₅). (`local_invariants.json`)

### 1.2 The hourglass product-quotient model

The product H₁ × H₂ maps quasi-étale onto X′ = (H₁ × H₂)/G (G acts faithfully on each factor, so no
element fixes a curve). So the orbifold Chern numbers of X′ are 1/16 of those of H₁ × H₂:

  K_{X′}² = 8·8·8/16 = 32,   e_orb(X′) = 4·8·8/16 = 16,   s₂^orb(X′) = 16 > 0.

Check against `REPORT.md`: s₂(X̃) = 16 − 80 = −64, and the local terms
Σ(c₂ − c₁²)(y) = 24·3/2 + 16·11/4 = 80 give s₂^orb = −64 + 80 = 16.

The quotient-singularity criterion needs Σh¹ > −s₂(X̃)/6 = 32/3. The model gives

  24·4/27 + 16·4/75 = 992/225 ≈ 4.41.

**It fails, by more than half of the target.** Equivalently, in the form of PART2 Lemma 3.1,
6Σℏ⁰ = 6(24·11/108 + 16·81/200) = 4016/75 ≈ 53.5 exceeds s₂^orb(X′) = 16.

Even the most favourable value ℏ⁰(1/4(1,1)) = 0 would give Σh¹ = 24·4/27 + 16·11/24 ≈ 10.89 > 10.67,
so the exact computation of item 1 is what decides the case.

### 1.3 Every contraction model of a seven- or eight-square surface

Let Y be a normal projective surface with quotient singularities whose minimal resolution is X̃_A
(k = 7 or 8). Such a Y contracts disjoint configurations of smooth rational curves on X̃_A, each the
resolution graph of a quotient singularity.

- **Admissible strings.**
  - On X̃_A, K = σ*O(k − 6), and X_A ⊂ P^{k−1} contains no line (`REPORT.md` §7: curves over lines
    have degree 2^{n−2} with n ≥ 3; a conic would need all k cells tangent).
  - So a smooth rational curve has C² = −2 − K·C. Either it is K-trivial (a node curve; these are
    pairwise disjoint) or C² ≤ −4.
  - Hence the strings have entries 2 or ≥ 4 and no two adjacent 2s. For k = 8, K·C = 2·deg C ≥ 4
    off the node curves, so the entries are 2 or even and ≥ 6.
- **Non-cyclic points.** A star-shaped quotient graph has three arms with (n₁, n₂, n₃) = (2,2,n),
  (2,3,3), (2,3,4) or (2,3,5) (Brieskorn). An arm with n = 3 is [3] or [2,2]; the first is a
  (−3)-curve, which would be a line, and the second is not admissible.
  - So only the dihedral stars ⟨b; [2]; [2]; c⟩ occur. Their centre b is ≥ 4, because it meets two
    node curves.
  - Their index-2 cyclic cover has the string [c reversed, 2b − 2, c]. The double cover of the
    resolution branched along the two [2] arms turns them into (−1)-curves, doubles the centre to
    square −2b and splits the third arm; contracting the two (−1)-curves gives the string. Check:
    D₄ ↦ A₃, and the group orders agree with the star determinants.
  - **Lemma** *(written proof, refereed for this case)*. Let H ⊂ G be a diagonal cyclic subgroup of
    index 2, and suppose an element of G ∖ H exchanges the two eigenlines of H. Then
    ℏ⁰(G) ≥ ℏ⁰(H)/2. This holds for the dihedral stars: H is not scalar, and a group preserving both
    lines would be abelian.
    - The resolution of C²/H maps to that of C²/G by a rational map that is a morphism off finitely
      many points, so forms extending over the G-resolution extend over the H-resolution (Hartogs).
    - Hence the G-obstruction space contains the R = G/H invariants of the H-obstruction space.
    - The exchanging element normalises the diagonal torus and swaps the weights
      (e₁, e₂) ↔ (e₂, e₁). Its trace on the torus-graded H-obstruction space comes only from the
      O(m) fixed weights e₁ = e₂, each of dimension ≤ m + 1, so it is O(m²).
    - This is the referee's averaging argument with weights in place of eigenvalues.
  - Hence h¹(G) ≤ (c₂ − c₁²)(G)/6 − ℏ⁰(H)/2, with c₂(G) = e(E) − 1/(2r) (`star_bound.py`).
- **Nef canonical class.** σ*K_Y = K_X̃ + Σ|a_i|C_i, so K_Y is nef.
- **The budget.** Miyaoka's orbifold BMY inequality K_Y² ≤ 3e_orb(Y) gives

    Σ_y (3c₂(y) − c₁²(y)) ≤ 3c₂(X̃) − c₁²(X̃) = 224 (k = 7) or 640 (k = 8).
- **The target.** The quotient-singularity criterion needs Σh¹ > −s₂(X̃)/6 = 32/3 (k = 7) or 64/3
  (k = 8).
- **The scan** (`chain_scan.py`; `chain_scan.json`). It covered every
  admissible string up to reversal: length ≤ 5 with entries in {2,4,5,6,8,12} and length 6 with
  entries in {2,4,5}, 4,608 strings in all. The largest ratio h¹/(3c₂ − c₁²) is 8/243, attained by
  [2] = A₁. Next come [2,4,2] at 0.0267 and [2,4,2,4,2] at 0.0261.
- **The star scan** (`star_bound.py`, 2 s; `star_bound.json`). It covered 304 stars: b ∈ {4,5,6,8}
  and third arms of length ≤ 3 with entries in {2,4,5,6}. The largest ratio bound is 0.0401 for
  ⟨4; 2, 2, 2⟩, then ⟨5; 2, 2, 2⟩ at 0.0375, ⟨6; 2, 2, 2⟩ at 0.0353 and ⟨4; 2, 2, [2,4,2]⟩ at 0.0351.
  Such stars do occur: a (−4)-curve over S = 0 on `7a` meets four node curves, and any three of them
  can be contracted with it.
- **Conclusion.**
  - For k = 7, Σh¹ ≤ 224·35020/874503 ≈ 8.97 < 32/3. **No such model satisfies the criterion.**
    With cyclic points only the bound is 224·8/243 ≈ 7.37.
  - For k = 8 with cyclic points only, Σh¹ ≤ 640·8/243 ≈ 21.07 < 64/3, so it fails.
  - With eight-square stars the bound does not quite close. The threshold ratio is
    (64/3)/640 = 1/30. Among the scanned stars of eight-cell type (all entries 2 or even ≥ 6,
    including the third arm), only ⟨6; 2, 2, 2⟩ exceeds it (≈ 0.0353; ⟨8; 2, 2, 2⟩ is at ≈ 0.0318).
    - Each such point adds at most 23365/529254 ≈ 0.0441 to the budget bound, and the slack is
      64/3 − 5120/243 = 64/243 ≈ 0.263. So the criterion fails for every model built from scanned
      point types with at most five ⟨6; 2, 2, 2⟩ points.
    - Either a better lower bound for ℏ⁰ of that star, or a count of the (−6)-curves meeting three
      node curves, would settle the rest.

Not covered by this statement:
- strings and stars outside the scanned ranges (conjecture: 8/243 bounds every admissible string);
- eight-square models with six or more ⟨6; 2, 2, 2⟩ points;
- models whose minimal resolution blows up X̃_A (Ω-bigness is a birational invariant, so these are
  legitimate test models).

For k = 9 the same bound allows 56.9 > 32, consistent with BTVA proving bigness there.

### 1.4 Symmetric differentials from the product structure on `7f`

On H₁ × H₂, S^mΩ = ⊕_{a+b=m} p₁*K^a ⊗ p₂*K^b. Their G-invariant sections are the reflexive symmetric
differentials of X′, about (16/6)m³ of them.

Near a fixed point, with local coordinates z₁, z₂ on the two factors, a form of type (a, b) is
f dz₁^a dz₂^b, i.e. F = ξ^a η^b in §1.1. If f vanishes to order k at the point, then on X̃_7f:
- along a node curve (ray (1/2,1/2)) the pole order is max(0, (m − k)/2), so at most m/2;
- along a (−4)-curve (ray (1/4,1/4)) it is max(0, (3m − k)/4), so at most 3m/4.

Mixing types lowers these only through the factor (ξ − η)^N in F, i.e. through d log(z₁/z₂), the
direction along the exceptional curve.

**The canonical-type forms.** A section ω ∈ H⁰(X̃, mK) gives the G-invariant a(dz₁dz₂)^m and so a
symmetric differential Γ(ω) of degree 2m, the construction of Grivaux–Restrepo–Rousseau. From the pole
formula, Γ(ω) is regular iff ω vanishes to order ≥ m along every exceptional curve, i.e.
ω ∈ H⁰(m(K − E − F)). Their criterion therefore needs K − E − F to be big.

On `7f` it is not: **K − E − F is not even pseudo-effective**, because K is nef and

  K·(K − E − F) = K² − K·E − K·F = 16 − 0 − 16·2 = −16 < 0.

So this route gives nothing *(written proof, unrefereed)*. Non-bigness of Ω is not proved.

**What is proved for `7f`** *(written proof; P1–P2 refereed)*.
- (P1) *Degree bound.* For f: C → X̃_7f not contained in Exc (E + F reduced, 40 curves):

    K·C ≤ 4g − 4 + N₁,   N₁ = number of places of the normalisation over Exc.

  Rational curves have canonical degree ≤ N₁ − 4; elliptic curves have canonical degree ≤ N₁. The proof
  is P1′ and covers fibres of the two isotrivial fibrations too. For curves transverse to both
  fibrations, the proof of Grivaux–Restrepo–Rousseau, Prop. 4.2 (with Serrano's decomposition
  K_S + E_red = N*_{F₁}(E) + N*_{F₂}(E)) gives the stronger intermediate (K + Exc)·C ≤ 4g − 4 + 2N₁.
  Their literal fibre case, (K − Exc)·C ≤ 2g − 2, does not give the incidence bound on its own. On a
  reduced multiple fibre (rational, four scalar and six node places) K·C = 2.
- (P1′) *The same bound by Riemann–Hurwitz on the product.*
  - Let C′ be a component of the preimage of C in H₁ × H₂, of degree n | 16 over C, with
    ramification indices e_Q ∈ {1, 2, 4} at the places Q of C̃ over the 40 singular points of X′.
  - Then 2g(C′) − 2 = n(2g − 2 + Σ_Q (1 − 1/e_Q)).
  - K_{H₁×H₂}·C′ = 16(d₁ + d₂), with d_i the degree of C′ → H_i. By Riemann–Hurwitz,
    16d_i ≤ 2g(C′) − 2, so K·C′ ≤ 2(2g(C′) − 2).
  - With K·C′ = n·K_{X′}·C this gives K_{X′}·C ≤ 2(2g − 2) + Σ_Q 2(1 − 1/e_Q).
  - Finally K_X̃·C = K_{X′}·C − F·C/2, with F the sixteen (−4)-curves. A place at a node gives at
    most 1, and a place at a quarter point gives at most 3/2 − 1/2 = 1, so we recover P1.
  - The local maximum is attained: the image of a line through the origin of C² has e = 4 and meets
    F once transversally.
- (P1″) *Ramified places* *(written proof, unrefereed)*. C′ dominates H₁ or H₂, so g(C′) ≥ 9 and
  2g(C′) − 2 ≥ 16 ≥ n. Hence:
  - Σ_Q (1 − 1/e_Q) ≥ 3 for rational C, so C has at least 4 ramified places, and at least 6 if all
    of them lie at nodes;
  - Σ_Q (1 − 1/e_Q) ≥ 1 for elliptic C, so C has at least 2 ramified places.
- (P2) *Bounded-incidence finiteness.* For each N, the curves of geometric genus ≤ 1 with N₁ ≤ N have
  bounded degree, so they form a bounded family. A positive-dimensional family of curves of genus
  ≤ 1 would sweep out a surface of general type, which is impossible. Hence there are finitely many.
- (P3) Every curve of genus ≤ 1 meets Exc, since its degree is at least 2. This agrees with
  `exotic/REPORT.md`.
- **Not provable with the present tools:** finiteness without a bound on N₁.
  - The product structure says exactly (K − E − F)·C ≤ 4g − 4. Since K − E − F is not
    pseudo-effective, this constrains nothing without control of the incidences.
  - Bigness of Ω_X̃ (or of a suitable subsheaf) would be one route. Every known sufficient criterion
    for it fails (item 2, §1.3 and the computation above), and no known inequality rules it out.
    Other routes are not excluded either. **Open.**

The orbifold X′ has c₁² > c₂^orb, so orbifold Bogomolov arguments control exactly the "orbifold"
curves of non-negative orbifold Euler characteristic. Those are the curves whose lift to H₁ × H₂ has
genus ≤ 1, and there are none. So this adds nothing to P3.

**Coordination.** The bundle-theoretic part ends here. The explicit list of curves of genus ≤ 1 on
`7f` (`seven/hourglass/`) would turn P2 into a full classification only together with a bound on N₁.

### 1.5 Check of the referee's unrefereed computations (`reviews/surfaces-invariants-part2/`)

**Scalar contractions — agree.**
- Their regular-tensor count gives ℏ⁰(1/r(1,1)) as a difference of two integrals, i.e.
  (r−1)²/(2r) − (r−2)/3 − 4/(3(r+1)²). For r = 2…6 this is 11/108, 1/4, 81/200, 76/135 and 425/588,
  equal to the polygon integrals of §1.1, which use a different method.
- Their global step is also correct.
  - The contracted curves span a negative-definite sublattice of NS, of rank ≤ ρ − 1 ≤ h¹¹ − 1 = 63.
  - At most 40 of them are node curves.
  - So 40·4/27 + 23·4/75 ≈ 7.15 < 32/3.
- The BMY budget of §1.3 gives the same conclusion by another route and extends it to chains and
  dihedral stars.

**Eight-square sign quotients — agree.** Each step checked:
- *Reduction.* With ≤ 6 visible cells, κ ≤ 0. With 7 visible cells, or 8 on `8b`/`8c`, the full
  B-root model has s₂^orb < 0 and the map to the quotient is quasi-étale.
- *The `8a` case with all eight cells visible.*
  - The local quotients of the A₁ germ are A₁, A₃ (via μ₄), D₄ (via Q₈) or 1/4(1,1).
  - The bound ℏ⁰ ≥ ℏ⁰(A₁)/e holds:
    - for 1/4(1,1) directly: 81/200 ≥ 11/216;
    - for A₃ directly from §1.1: 809/5400 ≥ 11/216;
    - for D₄ by their averaging argument. The non-central elements of Q₈ have eigenvalues ±i, so
      their traces on Sym^k ⊗ Sym^m and on the ω-divisible subrepresentation are bounded, and there
      are O(m) obstruction blocks. Pullback from the D₄ resolution to the A₁ resolution is regular
      off finitely many points.
  - Summing gives d·6Σℏ⁰(Y) ≥ 6·96·11/108 ≈ 58.7 > 16 = d·s₂^orb(Y).
- *Resolution quotients.* With π*K_Y = K_X − F, d·K_Y² = 128 − 2#F, and d·e_orb(Y) = 256 + 2#F, so
  d·s₂^orb(Y) = −128 − 4#F (c₂ = 256 for k = 8).
- *Seven visible cells.* The new exceptional fibre has weighted Euler number |L|(2 − j/2)/e_b, against
  |L|/2^j (j ≤ 2) or |L|/16 (j = 3) for the old point. Each case j = 0…3, e_b ∈ {1, 2} increases.
  K² can only drop by the negative-definite discrepancy term.

## 2. Conics and other negative curves on the seven-square surfaces

`negative_curves.py` lists the conics of the canonical models in P⁶, i.e. the smooth rational curves
with K·C = 2 and C² = −4. These are the components over the lines with n = 3 and over Q±; the
conic list is complete (`search/linear-sections/`, Theorem LS-plane). For each family it gives the
number of components and their incidences.

They are not all the known smooth rational curves. The census also has the following, nodal on the
canonical model and smooth on the resolution (referee of this report; `PART4.md` §3):
- 16 (−6)-curves on `7g` (K·C = 4), over the conic 9D² + 16S² + 8Sm − 8m² = 0, each meeting one node
  curve in two points;
- 16 (−10)-curves on `7d` (K·C = 8), over the plane quartic Z = −R(X) of `surfaces/quotients/`
  (Theorem 7), each meeting three node curves twice.

The catalogue of all known curves of genus ≤ 1, with (K·C, C², δ, node incidence) on the resolution,
is `curve_catalogue.json` (`PART4.md` §3).

Incidence rules *(written proof, unrefereed; from the Kummer structure of `REPORT.md` §7)*:
- Over a non-branch line through a triple point p of A, a component meets 2^{n−2} distinct node
  curves over p, once each. The stabiliser computation is: e_a, e_b, e_a e_b ∉ H_C and e_p ∈ H_C.
- Over a double point P = l_c ∩ l_d on the line, a component C meets e_c(C) in 2^{n−2} points.
- The components of one branch line are pairwise disjoint.
- Over a conic tangent to l_c, a component C meets e_c(C) in the 2 points over the tangency point.

| config | conics in P⁶ ((−4)-curves) | families (plane curve: number × node curves met each) |
|---|---|---|
| 7a | 40 | D = 0: 16 × 2; S = 0: 16 × 4; m = 0 (branch): 8 × 6 |
| 7b | 32 | D = 0: 16 × 4; S = 0: 16 × 2 |
| 7c | 56 | D = 0: 16 × 2; S = 0: 16 × 2; m + S + D = 0 (branch): 8 × 6; **3m + S + D = 0: 16 × 2 (non-degenerate)** |
| 7d | 48 | D = 0: 16 × 4; S = 0: 16 × 2; **2m + S = 0: 16 × 2 (non-degenerate)** |
| 7e | 32 | D = 0: 16 × 2; S = 0: 16 × 2 |
| 7f | 88 | D = 0, S = 0, S = D: 16 × 2 each; m = 0 (branch): 8 × 6; **Q−: 32 × 0** |
| 7g | 32 | D = 0: 16 × 2; S = 0: 16 × 4 |
| 7h | 64 | D = 0: 16 × 2; S = 0: 16 × 2; **Q−: 32 × 0** |

Q− is 3m² = 4(S² − SD + D²) in our orientation of `7f` and `7h`; it is Q+ in the transposed one.
Michaud-Rodgers' orientation of the hourglass uses Q+.

**The conic families on `7f` and `7h`.**
- The 32 lifts of Q− avoid the nodes: on both surfaces the triple points of A are not on Q−.
- C·e_c(C) = 2 for each of the six tangent cells c, and C·C′ = 0 otherwise.
- So the intersection graph is the Cayley graph of G/H_C ≅ (Z/2)⁵ (H_C = ⟨e_{c₀}⟩, c₀ the non-tangent
  cell) on the six images of e_c, which sum to zero. It is 6-regular, every edge has multiplicity 2,
  and it is bipartite (send each generator to 1 ∈ Z/2).
- Each colour class consists of 16 disjoint (−4)-curves. On `7f`, one class is exactly the 16
  exceptional curves of the product-quotient model.

**`7h` (7.VII).**
- **Structure.** It has the same conic configuration as `7f`. Its seventh cell (1,1) is not the
  centre. Its line passes through only two of the fifteen nodes of the six-line arrangement, which is
  the obstruction `exotic/REPORT.md` §1 identifies for the product mechanism.
- **Criterion fails here too.** Contracting the 16 nodes and one colour class gives a model with
  K² = 32 and e_orb = 80 − 24 − 28 = 28, so s₂^orb = 4. The criterion still fails:
  Σh¹ = 16·4/27 + 16·4/75 ≈ 3.22.
- **A product-quotient test.** For an unmixed product quotient (C₁ × C₂)/G with small diagonal
  action, the product maps quasi-étale onto the quotient, so K² = 2e_orb on the quotient model. With
  minimal resolution X̃₇ this means Σ_y (2c₂ − c₁²)(y) = 2·80 − 16 = 144. Here 2c₂ − c₁² is 3 for A₁,
  9/2 for 1/4(1,1), 48/7 for [4,2] and 55/6 for [2,4,2].
  - `7f`: 24·3 + 16·9/2 = 144 ✓.
  - `7h` with its 16 nodes and 16 disjoint conics: 48 + 72 = 120 ≠ 144. A model retaining exactly
    these singularities as separate exceptional fibres would need further contracted curves
    contributing 24. Models with different exceptional fibres, which change the local invariants,
    are not excluded by this arithmetic.
  - Whether `7h` is a product quotient at all is open. The hourglass track's function-field approach
    is the natural way to test it.

## 3. Task 3 (involution quotients)

Not done in this round. The list of involutions and their fixed lines is in `involutions.json`
(PART2 §3.3). The canonical models of the three n = 5 involution quotients of `7f` and of `7c`'s
remain to be computed. Given §1.3, they can matter only through non-cyclic singularities or through
blow-ups of X̃_A.

## 4. Reproduction

From the repository root with `.venv/bin/python`:

| script | output | time |
|---|---|---|
| `surfaces/invariants/local_invariants.py` | `local_invariants.json` (table of §1.1, with lattice-sum cross-checks for r ≤ 6) | 5 s |
| `surfaces/invariants/chain_scan.py` | `chain_scan.json` (4,608 strings) | about 2 min |
| `surfaces/invariants/negative_curves.py` | `negative_curves.json` | 3 s |
| `surfaces/invariants/star_bound.py` | `star_bound.json` (304 dihedral stars) | 10 s |

The cubic coefficients are exact rationals, from polygon clipping with Fractions. No floating point
enters any conclusion: the printed decimals are only for reading.

## 5. Statements for Lean

1. The rational identities of §1.2:
   - 24·4/27 + 16·4/75 = 992/225 < 32/3;
   - 32 = 2·16;
   - 24·3 + 16·9/2 = 144, and 48 + 72 ≠ 144.
2. The inequality chain of §1.3 for a given finite list of (h¹, 3c₂ − c₁²) values, with BMY as a named
   hypothesis.
3. K·(K − E − F) = 16 − 32 < 0 on `7f`, and the Riemann–Hurwitz counts of P1″: Σ(1 − 1/e_Q) ≥ 3 with
   terms ≤ 3/4 forces at least 4 terms.
4. The Cayley-graph facts for the 32 conics: (Z/2)⁵ with six generators summing to 0 is bipartite and
   6-regular.

## 6. Next

1. A proof of the ratio bounds for all admissible strings (8/243) and all dihedral stars (≤ 32/(3·224)
   for k = 7). With these, §1.3 becomes a theorem for seven squares: no criterion of
   quotient-singularity type can prove bigness on a contraction model. The toric integral of §1.1 is
   explicit enough for an asymptotic estimate in the entries. For eight squares, also bound ℏ⁰ of
   ⟨6; 2, 2, 2⟩ directly, or count the (−6)-curves on `8a` that meet three node curves.
2. For `7f`: decide bigness of Ω_X̃ directly. The global invariant sections are tensor products, so
   the extension conditions at the 256 grid points of R₁ × R₂ are conditions on jets of
   H⁰(K₁^a) ⊗ H⁰(K₂^b). The exact asymptotics of the extendable subspace is a finite-dimensional
   linear-algebra problem per m. Compute it for m up to about 12 and look at the growth.
   Bigness would give finiteness of curves of genus ≤ 1 on `7f`. Non-bigness would mean that only
   explicit enumeration, by the hourglass track, can settle it.
3. Test `7h` for a product-quotient model through the function field (hourglass track), using the
   necessary condition Σ(2c₂ − c₁²) = 144.

## References

- Y. D. Asega, B. De Oliveira, M. Weiss, *Surface quotient singularities and bigness of the cotangent
  bundle*, Part I (Eur. J. Math. 11 (2025)), Part II (arXiv:2312.03190).
- B. De Oliveira, M. Weiss, arXiv:1912.09566.
- W.-Y. Xu, *Symmetric differentials on weighted hypersurfaces*, arXiv:2609.27625, Theorem 4.1 and
  (4.1).
- N. Bruin, J. Thomas, A. Várilly-Alvarado, Algebra Number Theory 16 (2022), Prop. 3.3, 3.7.
- J. Grivaux, J. Restrepo Velasquez, E. Rousseau, *On Lang's conjecture for some product-quotient
  surfaces*, Ann. Sc. Norm. Super. Pisa (5) 18 (2018) 1483–1501 (Prop. 3.1, 4.2, Lemma 4.1).
- F. Serrano, *Isotrivial fibred surfaces*, Ann. Mat. Pura Appl. 171 (1996).
- R. Blache, *Chern classes and Hirzebruch–Riemann–Roch theorem for coherent sheaves on complex
  projective orbifolds with isolated singularities*, Math. Z. 222 (1996).
- Y. Miyaoka, *The maximal number of quotient singularities on surfaces with given numerical
  invariants*, Math. Ann. 268 (1984); G. Megyesi, *Generalisation of the Bogomolov–Miyaoka–Yau
  inequality to singular surfaces*, Proc. London Math. Soc. 78 (1999) (K_Y nef, log canonical).
- E. Brieskorn, *Rationale Singularitäten komplexer Flächen*, Invent. Math. 4 (1968) (the quotient
  graphs).
