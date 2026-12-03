# Referee report on the second exotic track, part 2

Reviewed [Part 2](../../exotic/second/PART2.md) and the incorporation of the [previous referee's corrections](../ns-field/REPORT.md).

| Claim | Verdict |
|---|---|
| 1. Theorem N | **Confirmed.** The delta inequality and finiteness hold on all three resolutions. The bounds 441 and 447 are recovered exactly. Miyaoka 1.3(ii) further lowers them to 331 and 335 on seven cells. |
| 2. Theorems F′ and M | **Confirmed with caveats.** Linear equivalence follows from the Picard group. The square-zero pencil and its descent hold. In M(ii) restrict the proper intersection assertion to distinct conjugates. |
| 3. Theorem F″ and del Pezzo projections | **Confirmed.** Good reduction proves the required ramification statement. The independent computation covers all 126 projections and recovers 1,144 geometric lines. Their nine-square components have compositum Q(ζ₂₄). |
| 4. Proposition Δ and the `7h` fibre | **Error in the descriptions of the loci and fibres.** The free-cell criterion and bounds hold with the scope below. The catalogue curve is an irreducible four-nodal fibre. Carlson's conics are components of reducible fibres. |
| 5. Proposition G, (★★), and the four-set discriminants | **Confirmed with caveats.** The identity holds with the finite quotient and its resolution specified below. All 78 discriminants agree. The associated local rule for singular plane images needs correction. |
| 6. Previous referee's six corrections | **Confirmed.** All six are incorporated. A separate sentence in §2.5 claiming that every known curve is in the negative part still needs correction. |

## Statements safe to cite

### Theorem N

**Status — written proof, independently refereed.** Work on the smooth resolution S, and let Y be a geometric integral curve. Put e = K·Y, let g be its geometric genus, and let δ = pₐ(Y) − g. The canonical divisor is nef and big. Miyaoka's Theorem 1.3(i) applies to any irreducible curve on this smooth projective surface of nonnegative Kodaira dimension. At α = 1 it gives

```text
0 ≤ (Y² + 3e − 6g + 6)/2 − 2(e − 3g + 3) + c,
c = 3c₂(S) − K².
```

Thus Y² ≥ e − 6g + 6 − 2c, and adjunction gives δ ≥ e − 4g + 4 − c. In particular δ is computed **on the resolution**. Passage through a surface node does not add a separate term. The exceptional curves have e = 0, Y² = −2 and g = δ = 0, and satisfy the inequality. [Miyaoka 2008, §§1, 3](https://ems.press/journals/prims/articles/2147) · [Local transcription](../../literature/MIYAOKA.md)

| Kept cells | c | Delta inequality | Negative Y, upper bound on e for g = 0, 1 | Smooth Y, upper bound on e for g = 0, 1 |
|---|---:|---|---|---|
| 7 | 224 | δ ≥ e − 4g − 220 | 441, 447 | 219, 224 |
| 8 | 640 | δ ≥ e − 4g − 636 | 1273, 1279 | 635, 640 |
| 9 | 1728 | δ ≥ e − 4g − 1724 | 3449, 3455 | 1723, 1728 |

The negative bounds are the integer consequences of the same α = 1 inequality as the previous review. For smooth rational curves, Remark A gives e ≤ c − 5. For smooth genus-one curves, Corollary 1.4 gives e ≤ c. In the negative case, e is bounded and −2 − e ≤ Y² ≤ −1. Orthogonal projection to K⊥, which is negative definite by the Hodge index theorem, bounds the numerical classes in a discrete lattice. A negative numerical class has at most one integral representative. The finite set with e = 0 consists of the exceptional curves. This proves negative-curve finiteness for seven, eight and nine cells by the same reasoning. [Previous referee, adjunction and the bounded negative part](../ns-field/REPORT.md#adjunction-obstruction-classes-and-the-bounded-negative-part)

For g ≤ 1 and Y² ≥ 0, combine adjunction and Miyaoka to get δ ≥ max(1 − g + e/2, e − 4g + 4 − c). Hence every infinite collection contains all but finitely many of its members in this range. On seven cells the two real-valued terms agree at e = 442 for g = 0 and e = 448 for g = 1. The adjunction term dominates at smaller e, and the Miyaoka term dominates at larger e.

**Status — written proof, independently refereed.** For a singular rational curve or a curve of geometric genus one with e > 0, Miyaoka 1.3(ii) applies. Put x = e − 3g + 3. It gives

```text
2x² ≤ c(Y² + 3e − 6g + 6) ≤ c(3e − 6g + 6 − 2 + (e mod 2))
```

when Y² < 0, using Y² ≡ e mod 2 from adjunction. Checking the integers in the α = 1 range yields (331, 335), (955, 959), (2587, 2591), for seven, eight and nine cells respectively. The smooth rational and exceptional cases satisfy these bounds as well. Since e is a multiple of k − 6, the last two pairs can be rounded down to (954, 958) and (2586, 2589). The seven- and eight-cell calculations also occur in the separate geometry report. [Exact arithmetic](check_bounds_and_characters.py) · [Geometry part 4](../../surfaces/invariants/PART4.md)

### Theorems F′ and M

**Status — written proof, independently refereed.** Let K be the splitting field of the geometric NS action. Here q = 0 gives Pic⁰ = 0, so geometric linear classes are geometric NS classes. The geometric Picard group is torsion-free by simple connectivity of the complex resolution and the exponential sequence. This last input allows Theorem F's action on NS⊗Q to be used integrally. An effective divisor with h⁰(O(Y)) = 1 is the unique member in its class, so the Galois-invariant class fixes the divisor as a subscheme, and the divisor descends. [Simple connectivity](../quotients/REPORT.md) · [Theorem F and integral NS](../ns-field/REPORT.md)

A curve moved by Galois over K therefore has h⁰ ≥ 2. Its conjugates are linearly equivalent. A distinct conjugate meets it in Y² ≥ 0. The irreducibility of Y and the existence of another divisor in the system rule out a fixed component. For Y² > 0 this argument allows base points. The integral members of a fixed complete linear system of geometric genus ≤ 1 form a constructible locus by stratifying the family by the genus of the normalization. An infinite such locus has a curve of parameters with general member of genus ≤ 1. The resulting family dominates S, since infinitely many distinct curves cannot lie in a proper closed subset of S. A smooth birational model of the total space then dominates S generically finitely and is fibred in curves of genus ≤ 1. Pullback of a big canonical class with ramification would make the total space of general type, which contradicts the restriction of its pluricanonical maps to a general fibre. This proves the claimed finiteness within a fixed linear system.

For Y² = 0, two members without a common component have no intersection, so the system is base-point-free. It maps onto a curve since its divisor square is 0. The pullback of a hyperplane can be the irreducible reduced divisor Y only when the image is a line and the connected-fibre part of the Stein factorization has degree 1 onto that line. Indeed, the pullback of a point by a finite map of degree greater than 1 is either supported at several points or has multiplicity. Hence h⁰ = 2 and Y is a full fibre. The Hochschild–Serre exact sequence maps an invariant geometric line-bundle class into ker(Br(K) → Br(S)). The all-equal board gives a smooth rational point, so this kernel is zero. The line bundle and its full pencil descend over K, with target P¹ over K. A moved Y has a parameter outside P¹(K). Its fibre class has e > 0, since the e = 0 curves are the exceptional (−2)-curves, so the smooth general fibre has genus 1 + e/2 ≥ 2.

### Theorem F″ and the del Pezzo enumeration

**Status — written proof, independently refereed.** Over Z[1/6] the nonzero 3×3 grid determinants are units, and each pair of distinct rows stays independent. The kept triple sections stay disjoint and no extra incidences appear. After blowing up the triple sections, the branch consists of the strict kept lines and the exceptional divisors, with relative simple normal crossings. In the sign group the inertia of an exceptional divisor is the sum of the three line generators through its center. At a crossing of an exceptional with a strict line this sum and the line generator are independent. At an ordinary double crossing the two generators are independent. After an étale base change extracting square roots of units, local normalization uses a square root of each branch parameter separately. This proves relative smoothness. The normalization is finite over the proper blow-up. Its generic fibre resolves the A₁ points minimally by the local resolution of the quadratic cone over each plane triple point. [Branch and blow-up description](../../surfaces/picard/REPORT.md)

For p ≥ 5 choose ℓ ≠ p. Smooth proper base change kills inertia at p on H²ₑₜ with Qℓ coefficients. The Tate twist is also unramified at p. The cycle class injection of NS⊗Qℓ and the freeness of NS show that this inertia fixes NS. The finite splitting field is thus unramified away from 2 and 3. F′ descends every rigid curve to that field. For a rational plane curve with rigid lift, the Kummer relations on the active nonzero cells have quadratic constants in the field of a lift. Their classes therefore belong to ⟨−1, 2, 3⟩. The ramification conclusion is uniform for k = 7, 8, 9. The splitting fields of the full geometric NS groups for k = 8, 9 are outside this calculation. [Kummer field of a component](../low-degree/REPORT.md)

**Status — computer algebra / numerics only (exact).** The independent check enumerates plane images of lines in every five-cell projection. A root-coordinate line maps by quadratic sections, so its plane image is a conic of degree two with generic degree one or a line with generic degree two. In the first case the conic is tangent to all five kept lines, so its dual is the unique conic through their five dual points when no triple is collinear. In the second case the active forms on the image line are linear, and the geometric Kummer rank is one exactly when they vanish at two distinct points. For a nonbranch image both points must be arrangement crossings because there are five forms. An image equal to a kept line is tested with the zero form omitted. This gives a finite list using crossed pairs of kept lines and the kept lines themselves.

The script computes the even-subset Kummer relations on rational parametrizations, first for each projection and then for all nine cells. The relation constants give the fields of the original lines and individual components of the nine-cell preimages. The cover degree and odd-place count yield each normalized genus and the root-coordinate degree. All 126 projection histograms by line-orbit size, genus and degree agree with the subject's two saved runs. There are 28, 76 and 22 projections with zero, one and two kept collinear triples, giving 1,144 geometric lines in 624 Galois orbits. In lexicographic grid order, three sample checks are these.

| Five-set | Number of root lines | Line and nine-cell component fields | Nine-cell genus, degree |
|---|---:|---|---|
| {0,1,2,3,4} | 8 | Q | 0, 2 |
| {0,1,2,3,6} | 4 | Q(√2) | 5, 8 |
| {0,1,3,5,7} | 16 | Q(√3) | 5, 8 |

The five bins count **root lines** (288, 24, 400, 64, 368), weighted by orbit size, and attach the genus and degree of any component above that line. Across the projections there are 3,632 component occurrences, with fields of degree 1, 2 and 4 for 2,368, 768 and 496 respectively. The square classes put every component in Q(ζ₂₄), and their compositum is exactly Q(ζ₂₄). This verifies that √5 can be dropped for these components. It also reproduces the four-line discrepancy with Auel–Singer's count of 1,148 in Proposition 4.3. Their field is a sufficient field for the classes they discuss. Their count of 384 distinct classes involves numerical equivalences and redundancies outside this computation. The script compares geometric genera, degrees and fields. Smoothness of individual components was outside the check. [Independent census](check_del_pezzo.py) · [Auel–Singer, §4](https://arxiv.org/abs/2609.09351v1)

### Proposition Δ and the fibre on 7h

**Status — written proof, independently refereed.** Take a smooth integral plane C different from the kept cell lines, with lift component Y of degree 2ʳ over C on a seven-square resolution. The inclusion of the single-cell sign e_c in its stabilizer is equivalent to c being free, by the annihilator of the relation space. The statement uses the full stabilizer, including any unramified part of the cover. All singularities of Y lie over contacts with a free cell. The occurrence and local multiplicity depend on the following local tests.

| Contact on C | Contribution on Y |
|---|---|
| One cell, order v odd | Each local branch has δ = (v − 1)/2. There are 2ʳ⁻¹ branches and e_c is an inertia generator. A simple contact is smooth. |
| One cell, order v even | The two local branches have intersection v/2, counted only when e_c is in the stabilizer. There are then 2ʳ⁻¹ such pairs. |
| Two cells, orders 1 and v | The local branches in square-root coordinates are (u, ±uᵛ) after étale units. They pair within Y exactly when the sign of the order-v cell belongs to the stabilizer. There are then 2ʳ⁻² pairs, of intersection v. |
| Kept triple, orders 1, 1, 1 | The four tangent directions on the node cone are distinct and the resolution separates them. |
| Kept triple, orders 1, 1, v ≥ 2 | After dividing the order-v root by a simple root in the resolution chart, two branches meet to order v − 1. There are 2ʳ⁻² such pairs if the sign of the order-v cell is in the stabilizer. |

Each contributing term is bounded by 2ʳ⁻² times the corresponding contact order charged to a free cell. Summing yields δ(Y) ≤ 2ʳ⁻² f d. In genus at most one the lift over a genus-zero C has at most four branch places, so r ≤ 3. Over a genus-one C it is étale and r ≤ 2. The even relation space of dimension 6 − r needs support of size at least 7 − r, hence f ≤ r. When Y² ≥ 0, adjunction gives δ ≥ 1 − g + 2ʳ⁻²d. Thus 1 ≤ f ≤ 3, with f ≥ 2 in genus zero and f ≤ 2 when r ≤ 2. If f = 1, g = 1 and Theorem N gives d ≤ 448/2ʳ⁻¹. [The local table being extended](../../exotic/second/REPORT.md#23-when-is-y-0)

**Status — computer algebra / numerics only (exact).** The four listed tangent roots (x,y,z,w) satisfy 2x² − y² − 2z² + w² = 0. The rational rank-one model is

```text
[ x+z      w+y     ]
[ w−y    −2(x−z)  ].
```

Its row and column ratios exhibit both rational rulings. On the given parametrized conic the four roots can be taken as i√2(15t+s), 2i(21t−5s), 39t−7s, √2(33t−s). They parametrize a line of one ruling. Their sign orbit has four lines in each ruling. The corresponding parameters have field Q(i,√2). The three remaining forms have four odd places {1, 1/9, 49/369, −1} in t/s and independent geometric square classes. Thus the degree-eight cover of each root line is irreducible and is the full fibre. The conic avoids kept triple points. Its two ordinary double crossings give two nodes each on the fibre. Hence g = 1, δ = 4, K·Y = 8, pₐ = 5 and Y² = 0. The four tangent coordinates give a two-dimensional space of forms, while the three other coordinates contribute independently by Kummer characters. Thus the span is P⁴, and the full pencil argument gives h⁰(O(Y)) = 2.

The dual conic parameter λ is 32/41 for this plane conic. It records a plane image and has four different fibre parameters for each ruling. Among smooth plane conics in the dual pencil, only λ = 32/41 and 2 have lifted components of normalized genus ≤ 1. At λ = 2 two more lines are tangent, leaving two odd places on the one remaining free cell. The four rational components in each fibre above a ruling line are Carlson's conics, 32 in total across the two rulings, over Q(√3). The third free-cell crossing gives λ = 9/5 and genus 3. The remaining smooth plane members, including infinity, have six odd places and generic rank three. The three degenerate plane members have parameters 0, 4/5, 1. This computes the possibilities for components dominating smooth plane conics. [Independent fibre calculation](check_fibre.py) · [Carlson conics on 7h](../surfaces-invariants-part3/REPORT.md)

### Proposition G and the discriminants

**Status — written proof, independently refereed.** On the seven-square resolution S let G be its order-64 sign group and Z the plane blown up at all kept triples. Take Y with trivial obstruction over a geometric integral Q-plane curve C distinct from the kept lines. The character components of [Y] are Galois-invariant, since Galois commutes with the sign action. A character nontrivial on the stabilizer annihilates [Y] under projection. For a nonempty T in the relation space, use the normal double cover W_T = S/ker χ_T → Z. The difference Δ_T = C_T⁺ − C_T⁻ on W_T uses signs with C_T⁺ the image of Y. Its pullback along the finite degree-32 map is a rational divisor class, and the projection formula gives

```text
e_T[Y] = (2ʳ/64) φ_T*Δ_T,
(e_T[Y])² = 2²ʳ⁻⁷ Δ_T².
```

The quotient has A₁ points at crossings of its branch. The deck involution fixes the class of each resolution exceptional there. Therefore the difference of the strict sheets on the resolution is already orthogonal to these exceptional classes and has square Δ_T². Pullback on rational numerical classes is injective. On a Galois-null piece the two sheets are consequently numerically equivalent. The trivial character is (2ʳ/64) times the pullback of the strict transform of C in Z and has square 2²ʳ⁻⁶(d² − Σ μ_p²). The orthogonal sum is exactly (★★), with the sum over nonempty relations. [Finite quotient and character pieces](../../surfaces/picard/REPORT.md)

**Status — computer algebra / numerics only (exact).** All 78 four-sets with no collinear triple have c_T equal to the discriminant of the four-variable diagonal quadric. For the four row vectors v₀,…,v₃ the null relation is given by signed 3×3 cofactors. Restrict the product of the four forms to the diagonal with endpoints v₀×v₁ and v₂×v₃. Its constant times the squared parameter product has constant equal to the product of those cofactors, including the sign. This is the square class of the determinant of the diagonal quadric. The classes 1, 3, 6, −2 and −3 occur 50, 12, 8, 4 and 4 times. The character describes the field of definition of the two rulings as families. A discriminant square alone does not provide a rational point on a ruling parameter conic. The displayed rank-one model supplies the split rulings in the 7h example. [Cofactor check](check_bounds_and_characters.py)

### Incorporation of the earlier review

**Status — written proof, independently refereed.** The negative-lattice band, finite-field splitting scope, repaired F3 including branch lines, and absence of class −6 all appear in the revised first report. The orbit sum uses distinct stabilizer cosets and (★) uses nontrivial characters with the indicated scope. The j export and its documentation now identify the intermediate double cover, which suffices for the isogeny-invariant CM test. [Revised first report](../../exotic/second/REPORT.md) · [Earlier review](../ns-field/REPORT.md)

## Defects

1. **Free contact does not imply singularity.** In the same 7h pencil at λ = 1/2, the conic meets the crossing (1:1:−1) of (−1,0) and (0,1), tangent to the former and transverse to the latter. The latter is free because the three extra forms have disjoint odd supports at this value. The tangent cell belongs to the four always-tangent cells and is nonfree. The two local branches (u, ±u²) belong to distinct components, so each is smooth there. This is a crossing counterexample even to the wording that only lists special contacts. State the implication and local tests above. [Exact contact](check_fibre.py)
2. **The 7h summary conflates a smooth plane conic, a singular fibre and its components.** The λ = 32/41 fibre is irreducible and four-nodal. At λ = 2 the rational conics are components of reducible fibres. Every smooth full fibre of the genus-five fibration has genus five. [Part 2, §1.3](../../exotic/second/PART2.md#13-the-test-case-on-7h-case_7hpy-exact)
3. **M(ii) needs a distinct-conjugate clause.** Every conjugate has the same linear class. The identity element fixes Y, and the proper-intersection argument uses a moved conjugate. For positive square the conclusion is a moving linear system with no fixed component, with possible base points. [Part 2, Theorem M](../../exotic/second/PART2.md#12-theorems-f-and-m)
4. **G(c) uses nonempty relations and (★★) uses the nonbranch scope.** State the model W_T explicitly, and take the pullback from the normal quotient. For the subsequent local formula the uniform identity is Δ_T² = 2 C̄² − 4(C_T⁺·C_T⁻), on the smooth double cover and its base obtained by blowing up branch crossings. For smooth C̄ the sheet intersection is (C̄·B)/2. For singular C̄, additional sheet intersections can occur on the branch as well. For example, with u² = x and branch x = 0, the integral image (x−y²)² = xy⁶ splits into u²−y² ± uy³ = 0. At the origin the sheets meet to order 8 by the intersection ideal (u²−y², uy³), while the branch intersection downstairs is 4. The extra intersection is at a branch point. [Part 2, Proposition G](../../exotic/second/PART2.md#2-curves-over-q-with-trivial-obstruction-the-prize-in-lattice-form)
5. **The revised first report still says the negative part contains everything found.** Its own preceding census exhibits a square-zero curve. Limit the sentence to the negative part of the classification. [First report, §2.5](../../exotic/second/REPORT.md#25-miyaokas-bound-for-negative-curves)

## Uncertain concerns

- The assertion that a non-K_A curve must be a multisection of every listed quadric fibration depends on the completeness of the smooth-conic census and the component-field checks used in the subject. This review verifies the specified 7h family. The general assertion remains conditional on those inputs.
- The examples in §2 establish that some degenerate classes satisfy the lattice conditions. Their existence and a bound on pairing with a del Pezzo class do not give an existence or non-exclusion theorem for the saturated lattice in arbitrary degree. The subject's qualification as an assessment is appropriate.
- The statement about nodes of a singular plane image needs local branch lifts, including the case of inertia at the node. The exact character formula above uses no such local classification.

## Optional suggestions

- Use the sharper Miyaoka 1.3(ii) bounds for the finite negative lattice enumeration. Keep the arithmetic genus and square band in the input.
- Record the dual-pencil parameter and the ruling-line parameter separately in fibre catalogues.

## Reproduction

Run from the repository root with SymPy. All three scripts are deterministic and use exact arithmetic.

| Command | Check |
|---|---|
| `.venv/bin/python -B reviews/exotic-second-part2/check_bounds_and_characters.py` | Miyaoka arithmetic, grid determinants and 78 characters. |
| `.venv/bin/python -B reviews/exotic-second-part2/check_fibre.py` | Explicit 7h roots and ruling points, branch places, pencil parameters and contact counterexample. |
| `.venv/bin/python -B reviews/exotic-second-part2/check_del_pezzo.py` | All 126 projections, geometric line and orbit counts, component fields, genera and degrees. |

## Statements for Lean

The supplied Part 2 draft remains unbuilt. The delta and negative-degree conversions, the integer bounds from Miyaoka 1.3(ii) as a named hypothesis, the 78 cofactor products, and the 7h polynomial identities are finite algebraic checks. Smooth proper base change, the intersection formulas and geometric descent are separate inputs.

## Next

1. Correct Proposition Δ, the 7h fibre description and the scope and local intersection statement after Proposition G.
2. Record Theorems N, F′, M and F″ with the qualifications above. Use 331 and 335 as the genus-dependent seven-cell canonical-degree limits for negative curves.
3. Cite the enumeration as a correction to the Auel–Singer line count and a field computation for the components. Keep the equivalence classes and full nine-cell NS field separate.
