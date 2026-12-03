# Referee report on the finite-field census of rational curves

The reduction arguments and the lifting exclusions support Theorems G, N and E with their local hypotheses. The rigid exclusions hold over ramified extensions, and the exceptional non-rigid class on `7g` is obstructed over those extensions too. Independent exact calculations reproduce all 128 recorded map degrees on seven to nine cells, all 32 non-lifting certificates, the 12 positive controls in the main census, and the small degree counts below. Statements about visibility outside those cases need the claimed field, chart or reduction, and degree hypotheses.

The review is of [the finite-field census report](../../search/ff-census/REPORT.md) and its code and data at `0a26d67`. The unbuilt Lean draft and later anchor modes were outside this review.

## Verdict

| Claim | Verdict | Scope |
|---|---|---|
| 1. Theorems R and R′ | Confirmed with stated caveats | R needs a good chart and the range includes lower root degrees. R′ needs geometrically integral, non-degenerate embedded reduction. Use the normalization map's generic degree one in the proof. |
| 2. Rigid lifting test and the `7g` second-order test | Confirmed | The finite nonzero residual applies after a unit gauge slice and remains nonzero after ramification. The `7g` first and quadratic classes are independent. Exact models certify the positive cases. |
| 3. Enumeration and validation | Confirmed with stated caveats | Exhaustive for the listed mode and degrees. The planar skip retains tuple counts only. Independent small runs and all specified positive controls agree. |
| 4. Theorem S | Confirmed | The polynomial identity gives the obstruction at points where the two kept cells are nonzero. |
| 5. Theorems G, N and E | Confirmed with stated caveats | G concerns good embedded reduction, E good charts in the specified residue field, and N uses the now-refereed field bound plus G at 73 and degree at most five. A bad-reduction conclusion leaves the possibility of curves with that reduction. |

## Statements safe to cite

### Reduction and the census range

**Status — written proof, independently refereed.** Theorem R applies to a morphism from `P¹_K` with homogeneous root forms of degree `d` over a DVR of residue characteristic at least five. A chart includes a change of source coordinates and a common scaling making the coefficients integral and primitive at the prime. If its reduced nine cell forms are pairwise nonproportional and none vanishes identically, divide the reduced kept root forms by their homogeneous gcd `h`. The defining relations are homogeneous quadratics, so the resulting tuple is on the reduced surface. The nine value forms are divided by `h²`, preserving non-degeneracy. The new tuple is base-point-free with degree `d−deg h≥1` and is a census tuple over the residue field. The census in the report is over `F_p`. R itself works over other residue fields with the corresponding census. It permits a multiple cover, including an inseparable one.

**Status — written proof, independently refereed.** For R′, let the curve be geometrically integral of geometric genus zero and let its projective closure over the complete DVR have geometrically integral, non-degenerate special fibre. Normalise this closure. The map is finite by excellence and has generic degree one. The generic fibre is the smooth normalization of the generic curve. Specialisation commutes with finite pushforward of cycles. Consequently the normalisation's special fibre has one component, with multiplicity one and birational map to the given special fibre. Normality of the total surface gives the depth condition that excludes embedded points in the Cartier special fibre. Thus the fibre is geometrically integral and its arithmetic genus is zero by flatness. A geometrically integral curve of arithmetic genus zero over a finite field is smooth and isomorphic to `P¹`. A point lifts by smoothness and Hensel. The resulting smooth proper genus-zero model with section is `P¹` over the DVR. This argument also supplies the local split parametrisation if the generic normalization was originally known only to be a genus-zero form. The pullback of the embedding line bundle has degree `d` on both fibres. The special-fibre normalization map is consequently a base-point-free birational census tuple of root degree `d`. [Specialisation of cycles, Fulton §20.3](https://doi.org/10.1007/978-1-4612-1700-8)

A good chart can have base points before cancellation or drop the degree of the image by becoming a multiple cover. A rational map in characteristic `p` can have a Frobenius factor only if its root degree after cancellation is divisible by `p`. The normalization of its image and the source of the map then play different roles. Reducible or non-reduced embedded special fibres require separate arguments to identify a component or a parametrisation. Their component degrees with multiplicities sum to the original degree, but a usable residue-field chart need not result. With a good chart, availability of its tuple over `F_p` follows from the chosen local model and not from the abstract splitting field alone. At all but finitely many places of the definition field of a non-degenerate curve, the embedded model has geometrically integral non-degenerate reduction by spreading out. This last assertion does not make any of the particular tested primes good.

### Lifting over arbitrary finite extensions

**Status — written proof, independently refereed.** Consider the integral equations `F(x)=0` for the coefficients of a root tuple. At a rigid reduced tuple, the kernel of `J=DF mod p` equals the four-dimensional tangent space of source changes and scalar multiplication. Fix four coefficient values using a unit minor of the derivative of this group action near the identity. Over every finite extension of `Q_p`, a lift with that residue can be put on this slice by solving the smooth unit system for the four group parameters. A square subsystem of the equations has a unit Jacobian on the slice. Its unique solution in the residue ball is the base change of the Hensel solution over `Z_p`. Hence a nonzero residual in any other equation rules out a full lift with this residue over every finite extension. Computing it modulo `p³` suffices for valuations one or two. Finite precision vanishing gives a candidate. Existence for the positive cases here follows from the exact models below.

For the one extra tangent direction, choose it on the gauge slice and denote an integral lift of the vector by `v`. Write a hypothetical solution as `x₀+u v+w`, with `w` in the variables used in a unit Jacobian minor and all displacements in the maximal ideal. In the minor equations, `Jv≡0 mod p` gives

```text
val(w) ≥ min(val(p), 2 val(u)).
```

Indeed below that minimum the linear term in `w` would have the unique smallest valuation. Project to the cokernel of `J mod p` by integral lifts of left null vectors. The leading residual is `p e+u² g`, where `e=[F(x₀)/p]` and `g=[Q(v)]` for the quadratic part `Q`. The terms containing `p u`, `p w`, `u w` or `w²` have strictly larger valuation than the minimum. If the valuations differ, the lower valuation term survives since both classes are nonzero. When the valuations agree, independence of the classes after residue-field extension precludes cancellation. Thus the result applies also when `2 val(u)=val(p)` is possible because of ramification. A failed lift over `Z/p²` alone would be insufficient. For example `u²=p` lifts over a ramified quadratic extension.

**Status — computer algebra / numerics only (exact).** For `7g`, `p=13`, `d=8`, the 63 coefficient variables and 68 equations have Jacobian rank 58 and gauge rank four. After elimination, two rows of the ten-dimensional cokernel have coordinates `(e,g)=(0,2)` and `(7,1)`. The determinant of this pair is 12 modulo 13. The full audit independently obtains 44 birational classes and 84 classes of map degree two. Of the 44, the rigid negative tests give 22 residuals of valuation one and nine of valuation two. The non-rigid case gives one second-order exclusion, and the remaining 12 have the exact characteristic-zero models below. [Independent deformation and degree checks](check_lifting.py)

The exact degree calculation takes the gcd in `F_p[U,V]` of the fibre equations `x₀(U)x_i(V)−x_i(U)x₀(V)`. Over the coefficient field `F_p(U)` this is the generic fibre algebra on the affine chart of the source. Its degree in `V` gives the total map degree, with multiplicities, since infinity is absent from the generic fibre. This replaces the report's random specialisations, including for the degree-two cases whose non-birationality is used in Theorem G.

### Enumeration and exact validation

**Status — written proof, independently refereed.** In the audited implementation a nonzero anchor form is normalised using source `PGL₂(F_p)` and the common root scale. The projective binary forms are partitioned by a BFS with generators translation, primitive dilation and the interchange of source coordinates. On each anchor the known squares determine the right side of a linear relation for the next pair of squares. Factoring the associated binary product and allocating its homogeneous factors between the two degree-`d` factors is exhaustive. In the nonsplit case Galois conjugacy imposes the paired exponents and the quadratic norm on the unit. This includes the factors at infinity. Known squares determine the check steps, and the free steps, when needed, enumerate all roots up to signs. The final zero and proportionality checks are performed on all nine cell forms. A common homogeneous root factor is removed by passing to a lower-degree census, and its multiples are filtered out of the given degree.

The records are parametrised maps modulo source change, common root scaling, independent root signs and the stabiliser of the cell set in the board group. Square scaling on the tuple of plane forms is exactly the scaling induced by a common root scale. The lexicographic canonical plane tuple identifies the required factor of this group action. Irreducibility of the square-root surface over the algebraic closure follows from the independent linear-form ratios. The diagonal quadrics and sign action show it spans the ambient space. A plane contained in it would therefore equal the surface, which is impossible. A plane curve of degree greater than two in the model would force its plane to lie in the model, since all the restrictions of the quadrics would vanish on the plane. Thus the planar skip for degree greater than two removes only multiple covers of lines or conics from the orbit list. It records counts of tuples for those covers.

**Status — computer algebra / numerics only (exact).** The direct square-table enumeration avoids the source's factorisation solver and uses complete matrix orbits to quotient the small cases. For each of `7f` and `7h`, in root degrees `1,2,3` it gives `(0,0,0)` over `F₅` and `F₇`, and `(0,1,0)` over `F₁₁`. The canonical representatives agree. The `6p` line counts up to the stated equivalence are zero at 5 and 7 and one at 11 and 13. On `9a`, with the nonzero centre condition and with degeneracies included, the degree-two enumeration yields one class at each of 5, 7, 11 and 13, with plane image a coincidence line. The proof below treats the centre-zero case omitted by that anchor. [Independent small census](check_small.py)

**Status — written proof, independently refereed.** On the nine-square surface with centre zero, the eight nonzero cell forms pair antipodally and have four distinct branch places on the centre line. The four antipodal-pair inertia masks generate an effective group of rank three. The geometric normalized lift has degree eight and genus one in characteristic at least five, so this anchor exception contributes no conic. Over `S=0` or `D=0` the three distinct cell values give the smooth rational conic `X²+Y²=2Z²`, with geometric degree four onto the coincidence line. Each line gives `2⁸/4=64` geometric sign components. This explains the 128 conics in the audited degree-two census, in agreement with Carlson's characteristic-zero list. Similarly, the exact `6p` root line over `Q(√3)` maps isomorphically to the plane conic and has 32 sign images. Each of the two seven-cell extensions considered has degree two over the plane conic and 32 geometric sign components. [Carlson classification review](../carlson-second/REPORT.md) · [Refereed conic comparison](../low-degree/REPORT.md)

**Status — computer algebra / numerics only (exact).** Exact characteristic-zero root models and their residue tuples identify all positive controls. In each listed split case the exact model matches the recorded tuple by source matrix, board symmetry and square scaling. The resulting reduced root map is base-point-free and birational. For the six-square Bremner control this uses the known six quartic roots and checks all four primes. The model check concerns the reductions of parametrisations. Good reduction of an embedded closure in the sense of R′ is a separate hypothesis in the exclusion theorem. [Exact models and residue comparisons](check_controls.py)

| Control | Root degree | Matched primes |
|---|---:|---|
| Bremner's `6p` lines over `Q(√3)` | 1 | 11, 13 |
| Bremner's `6k` polynomial family | 4 | 5, 7, 11, 13 |
| `7f` and `7h` conics over `Q(√3)` | 2 | 11, 13, 23, 73 |
| `7g` over `Q(√2,√3)` | 4 | 23, 73 |
| `7d` Γ_A2 over `Q(i)` | 8 | 5, 13 |

At 5 and 7 no class of the given conic degree on either `7f` or `7h` is present. For `7g` at 5, 7, 11, 13, 17 and 19 no degree-four class is present. To construct its exact root model, first parametrise its plane conic by `(m,S,D)=(2u²+2v²,u²−2v²,4uv)`. The two corner forms `u(3u−4v)` and `u(3u+4v)` are nonsquares on this parameter line. Choose `a²+b²=6h²` and take `u=h², v=(b²−a²)/8`. The seven roots include `ha,hb,√3u,√2(u−v),√2(u+v)` and the two forms `u±2v`. Standard rational coordinates for that conic over `Q(√3)` give `h=s²+t²`, `a=√3(s²+2st−t²)` and `b=√3(−s²+2st+t²)`. The degrees and field agree with the prior conic calculation. The `Q(i)` model is obtained from the independently refereed rational parametrisation of Γ_A2 after the reflection in `S`. [Γ_A2 model and exact field](../quotients/REPORT.md)

### Theorem S

**Status — written proof, independently refereed.** The polynomial identity is

```text
(4S−3m−2D)²−12(m−S)(m−S+D) = 4(S²−SD+D²)−3m².
```

Thus on the stated conic the product of the two cells has class 3 at a rational place where both are nonzero. Two nonzero entries in the same rational square class have square product, so they cannot both be required squares up to common scale. This blocks an admissible rational board on the indicated configurations, which both keep these cells. The six tangent restrictions in the stated rational parametrisation independently give the listed square classes, including both classes 1 and 3. [Exact identity and parameter check](check_controls.py)

### Consequences at the listed primes

**Status — written proof, independently refereed, using the exact census.** Theorem G applies to a geometrically integral genus-zero curve on the indicated root model with non-degenerate, geometrically integral embedded special fibre at a prime of residue field `F_p`. R′ places it in a birational class of its own root degree. The rigid and second-order exclusions remove the obstructed classes. The exact positive models, together with rigidity and the liftability of the finite-field changes of gauge, give uniqueness in the residue class over the local field and its extensions. Equality of the curves over a number field extension follows by base change. The precise fields of the surviving geometric components have already been computed by their square-class relations. Each is nontrivial. Thus a `Q`-defined non-degenerate curve of geometric genus zero has bad embedded reduction at each of the listed primes for which its degree lies in the corresponding range. The eight respective cutoffs are `10,9,8,8,7,7,6,5` at `5,7,11,13,17,19,23,73`. This is a bad-reduction constraint at finitely many places.

With Theorem F refereed, Theorem N is a corollary for a non-degenerate genus-zero strict curve of negative square on the seven-cell resolution with root-model degree at most five. Use good embedded reduction of the image on the root model at some prime over 73 of a field of definition inside `Q(ζ₂₄)`. Since 73 splits there, the residue degree is one. The three possible configuration types are `7f,7h,7g` with the exact models in the table. Good reduction and the degree cap remain hypotheses. [Refereed field bound](../ns-field/REPORT.md)

For Theorem E, an empty prefix of the finite census excludes all corresponding good charts by R. If the first nonempty root degree is `D` and all its classes are obstructed, degree `D` is also excluded. Cancellation in a good chart of root degree at most `D` would either produce one of the absent smaller classes or give an integral lift of that base-point-free degree-`D` class. The exact cutoffs are per configuration and residue field `F_p`. In particular E holds for totally ramified local extensions at the stated primes. All 96 bounds in the table reproduce by scanning the records with this rule. [Table 4](../../search/ff-census/REPORT.md#6-theorems) · [Bound recomputation](check_lifting.py)

## Defects

1. **The visibility equivalence is too broad.** A degree-one prime in a field of definition supplies the residue field for a local census. The statements in the outcome, the reduction table and §4.1 about seeing curves exactly at split primes need the scope of the exact controls or the chart and reduction hypotheses of R and R′. A curve defined over a larger residue field can specialise to a curve whose image descends to `F_p`. The degree-one condition is a condition for using the stated local chart argument.
2. **The R′ proof should say “generic degree one”.** Normalisation can change a singular generic curve. The proper pushforward argument already needs only degree one and gives the result. The table's row for reducible and non-reduced embedded special fibres has no general automatic passage to a census component. The component degrees with multiplicities sum to the degree of the generic curve, even when none supplies the required chart.
3. **Finite precision vanishing and special-fibre sampling do not certify the positive or multiple-cover cases by themselves.** In the reported map-degree routine the generic degree is inferred from sampled affine fibres, which can include exceptional fibres or omit a point at infinity. The exact generic gcd reproduces all of its values used here. The exact characteristic-zero models and the residue matches certify existence for the 12 positive classes. The printed second-order proof should also include the case `val(p)/2<val(u)<val(p)`, in which the first-order term dominates.
4. **Distinguish the scope of N from the scope of G and E.** Nonnegative self-intersection removes the field conclusion of Theorem F. The reduction and lifting arguments in G and E still apply with their own hypotheses. Table 4 gives bounds certified by the empty-prefix and first-obstruction argument. Maximality against charts with base points above the first non-lifting class would require a further argument.

## Uncertain concerns

- The independent enumeration checks the small runs specified above. The full large-degree census has been audited by its algorithm, by presence and status of the 720 distinct run records, and by exact checking of the exported classes. The full large-degree search was not independently re-enumerated.
- Degree two on `9a` with the centre nonzero was recomputed at 5, 7, 11 and 13. The centre-zero case was treated by the geometric degree and genus calculation, which is independent of the anchor.

## Optional suggestions

- Use the exact two-variable gcd as the exported map-degree certificate.
- Name the local field and root degree beside any claim of completeness. Distinguish the moduli of parametrised maps from the set of geometric image curves.

## Reproduction

Run from the repository root with the usual compute limiter and the project's Python environment. The review scripts use exact integer, finite-field and algebraic arithmetic with no random seeds.

| Command | Check |
|---|---|
| `.venv/bin/python -Bu reviews/ff-census/check_small.py` | Independent degree ≤3 census on `7f`, `7h`, the `6p` lines and the `9a` degree-two control. About 9 seconds. |
| `.venv/bin/python -Bu reviews/ff-census/check_lifting.py` | Run coverage, exact generic fibre degrees, Jacobians, rigid residuals, the exceptional second-order rank and the 96 chart bounds. About one second. |
| `.venv/bin/python -Bu reviews/ff-census/check_controls.py` | Exact characteristic-zero models, residue matching and Theorem S. About one second. |

## Statements for Lean

The polynomial identity in Theorem S, the orbit and square-table checks in small degrees, and the finite ranks and residuals used in the lifting certificates admit explicit finite statements. R′ additionally uses normalisation and specialisation of proper cycles. The ramified second-order exclusion uses the valuation estimate above.

## Next

1. Keep the local reduction and degree hypotheses in every statement of visibility or completeness.
2. Cite the exact generic fibre and obstruction calculations and the exact positive models in the proofs of G and E.
