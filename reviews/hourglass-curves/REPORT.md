# Referee report on the hourglass graphs and the nine-square resultant

The degree-one projection classification on `7f` holds. The degree-three exclusion now has an exact certificate. There are ten rational and six elliptic **graphs in the base**. Their inverse images have 64 rational and 24 elliptic components. The nine-square inequality in Theorem 3.1 also holds. Both nonlinear factors of its resultant fail the dual-leaf test.

| Claim | Verdict | Status of the citable statement below |
| --- | --- | --- |
| A1. Cover, inertia, invariants and fibres | Confirmed with stated caveats. Multiplicity four is on the singular quotient. | written proof, independently refereed |
| A2. Classification where a base projection has degree one | Confirmed with stated caveats. The numerical cubic step is replaced below. Counts refer separately to base graphs and geometric components. | written proof, independently refereed |
| A3. Arithmetic of the listed curves | Confirmed. The field is an upper bound and the obstruction concerns all nine entries. | written proof, independently refereed |
| A4. Theorem 4.1 | Confirmed with stated caveats. The restricted finiteness is valid. Two claimed routes to unrestricted finiteness need extra input. | written proof, independently refereed |
| A5. Three-node condition and the product domination of `7a` | Confirmed. The genus-nine factors are double covers of the elliptic curve with CM by i. | written proof, independently refereed |
| A5. `7b` through the specified Kummer model | Confirmed with stated caveats. The branch genus excludes the construction with a branch divisor supported on coordinate fibres after an isogeny. | written proof, independently refereed |
| B. Nine-square Theorem 3.1 | Confirmed with stated caveats. Lemma 3.0 needs the projection correction below. The exact resultant and non-leaf test reproduce. | written proof, independently refereed |

The checks use the hourglass representative releasing `(1,−1), (−1,1)`. The scope on the nine-square surface is Theorem 3.1 and its dependencies in §3. [Hourglass report](../../seven/hourglass/REPORT.md) · [Nine-square report, Part 2](../../nine/genus-one/PART2.md) · [Configuration names](../../surfaces/invariants/NAMES.md)

## Statements safe to cite

### A1. Model and fibres

**Status — written proof, independently refereed.** Write `Z=(H₁×H₂)/G` and `Y→Z` for its minimal resolution. Over an algebraic closure, the displayed equation for `W⁴` follows from `(h₂,₁/h₁,₁)⁴` by clearing a fourth power and a constant. Dividing `h₂,λ/h₁,λ` by `h₂,₁/h₁,₁` and clearing a square in its square gives the two displayed quadratic equations. Their valuations at `∞,1,ω,ω²` give `(1,0,0),(1,1,1),(3,1,0),(3,0,1)` in `C₄×C₂²`. The respective partners `0,1,ω,ω²` on the second line have the opposite vectors. There is no branch at `u₂=∞`. Either set of four vectors generates `G`, so the three equations give degree 16 and recover the diagonal invariants.

At each crossing, the kernel of `(i,j)↦i g+j h` in `(Z/4)²` is scalar of order four at a matching pair and scalar of order two elsewhere. There are four points above each of the four matching crossings and two above each other crossing. This gives 16 points of type `1/4(1,1)` and 24 nodes on `Z`. Each factor has `2g−2=16(−2+4·3/4)=16`. In the character coordinates of the equations, the dimensions on the first and second factors pair with the same index, since their inertia vectors have already incorporated inversion on one side. The nontrivial-character dimension formula is `−1+Σ⟨−χ(g_b)⟩`, with `χ` written additively in `Q/Z`. The two dimension sums are nine and their dot product is seven. The quotient singularities are rational, so `p_g(Y)=7`. The free locus of the product has Euler number zero, since there are 256 points with nontrivial stabilizer and `e(H₁×H₂)=256`. Replacing the 40 quotient points with rational curves gives `c₂(Y)=80`. The quotient has canonical square 32 and each `(-4)`-curve lowers it by one, giving `K_Y²=16`. [Product-quotient review](../hourglass-product/REPORT.md) · [Inertia and character check](check_graphs.py)

Each projection on `Z` has four fibres `4Φ`, with rational reduced fibre `Φ`. In `H_j→H_j/⟨g⟩`, the three nonidentity elements fix respectively `4,16,4` points, giving reduced genus zero. The eight reduced supports dominate `m=0` under the map to the value plane. On `Y`, the total fibre over each of those same base points is `4Φ̃ + 2ΣE₂ + ΣE₄`, with six nodal exceptional curves `E₂` and four exceptional curves `E₄` of square −4. In the local cover, the base coordinate is the fourth power of the corresponding parameter. Blowing up the origin upstairs and descending through scalar inertia of order two or four gives exceptional orders two and one. Consequently the special fibres on `Y` are reducible and have multiplicity gcd one. The general fibre of either projection has genus nine. [Geometry of the quotient and the centre fibres](../hourglass-product/REPORT.md#2-curves-and-the-finite-maps)

### A2. Base graphs and their components

**Status — written proof, independently refereed.** For a non-fibre base curve, the monodromy at a point of its normalization is `e₁ g+e₂ h` in `G`, with zero degree contributed by an unmarked coordinate. Riemann–Hurwitz gives `2g(D̃)−2=|G_D|(2g(C)−2+w)`, where `w` is the sum of `1−1/ord(e₁ g+e₂ h)`. When the base is rational, the inertia vectors generate `G_D`. In particular a graph of `f` can contribute curves of genus at most one exactly when `w≤2`.

Suppose the first projection of the base curve has degree one and `deg f=d>0`. There are four distinguished source points. Let `k` of them cancel and let `b` be the number of unmarked source points over the target grid with index indivisible by four. The four distinguished points cost at least `(4−k)/2` and those `b` points cost at least `b/2`, giving `b≤k`. Riemann–Hurwitz for `f` gives `2d+2≤#f⁻¹(B₂)`. The other unmarked preimages over the target grid have index at least four, so

```text
2d+2 ≤ #f⁻¹(B₂) ≤ 4 + (4d−k−b)/4 + b ≤ 4+d+k/2 ≤ 6+d.
```

This gives `d≤4`. For equality `d=4`, all four distinguished points match with index one, and there are two unmarked preimages of index four. Each target fibre already contains a matching point and cannot contain another point of index four. This rules out degree four. The argument also applies with the two lines exchanged.

The independent profile check allocates the distinguished source labels among the slots of each of the four target partitions. Each label occurs at most once. Unallocated labels lie off the target grid and contribute weight `3/4` each. The slot partitions retain the unmarked points and their indices. The only necessary filters used are Riemann–Hurwitz and `w≤2`. It gives 12, 1, 0 profiles in degrees 2, 3, 4 in either orientation.

- **Degree 2.** Every surviving profile has two unramified fibres occupied by the four distinguished source points and two simply ramified fibres over the other target values. Conjugate the degree-two map to squaring. Its source quadruple is `{±r,±s}` and its target quadruple is `{0,∞,r²,s²}` with `rs≠0`. Both distinguished quadruples have equianharmonic cross-ratio. For the source, substituting `λ=((r−s)/(r+s))²` in `λ²−λ+1=0` gives `r⁴+14r²s²+s⁴=0`. For the target it gives `r⁴−r²s²+s⁴=0`. Subtracting gives a contradiction.
- **Degree 3.** Each distinguished source point goes to its matching partner with index one. The other point in each marked fibre has index two. In the orientation sending infinity to zero, write `P=(x−r)²`, `Q=L(x³−1)+r²x²+x−2r`. The simple zero at infinity forces `deg Q=3`. The fixed values at the three cube roots of unity force the displayed remainder for `Q` modulo `x³−1`. For each such root `c`, the quadratic `(P−cQ)/(x−c)` must have zero discriminant. Taking the two pairwise resultants in `L` against the equation for `c=1` gives polynomials of degree eight with gcd one in `Q(ω)[r]`. Thus there is no common specialization. Inversion on both lines exchanges the two orientations and preserves the pattern of matched labels. [Exact degree-three check](check_graphs.py)
- **Degree 1.** At least three of the four distinguished points must map to distinguished points. With at most two such images there are at least four unpaired places of order four. Specifying a bijection on three points determines a Möbius map. Exact enumeration gives 60 distinct candidates and the following 16 survivors. [Möbius and image check](check_graphs.py)

| Base graphs | Weight | Cover degree per component | Geometric components in total | Plane image |
| ---: | ---: | ---: | ---: | --- |
| 4 | 3/2 | 4 | 16 rational | `4(S²+SD+D²)=3m²`, the nonexceptional Michaud–Rodgers conics |
| 6 | 1 | 2 | 48 rational | `S=0`, `D=0`, `S+D=0`, two graphs per line |
| 6 | 2 | 4 | 24 elliptic | The two conics in each of `Q_A,Q_B,Q_C` |

The degrees in the table are relative to the base graph. In particular meeting a general fibre once is a condition on the **base image**. Including constant projections adds the eight rational reduced special fibres on `Z`. If curves contracted to points of the base are included on `Y`, they contribute the 40 exceptional curves separately.

To identify the plane images, the checker substitutes each Möbius map into the product coordinates `F,J` and `m²=4(u₁³−1)u₂(u₂³−1)`. It first checks nonconstancy, then tests the three linear equations and the Michaud–Rodgers equation on the rational graphs. For an elliptic graph it finds exactly one `(U,V)` out of

```text
(2m²−2SD, S−D), (2m²+2S(S+D), 2S+D), (2m²+2D(S+D), S+2D)
```

with `U²=3m²V²`. The two signs of `U/(√3 V)` give the two centre values and the two smooth conic images `U=±√3 mV`. In each elliptic graph the rational function `S/D` has degree four. Its projection on each plane conic has degree two, since `(1:0:0)` is off the conic. Each graph therefore maps with degree two to either signed conic after choosing the sign of the centre. The degree-four cover components split two to each sign. Indeed `v₁v₂` is a rational multiple of `W²`, so the centre sign is the nontrivial character given by the first coordinate modulo two. All inertia vectors on an elliptic graph have even first coordinate. [Exact image check](check_graphs.py)

**Scope of the conic count.** The same six conics are already present up to conjugation in the quadratic conic census. All eight geometric components over each conic have genus one, as the square classes below show. The graph theorem accounts for four of these eight over each conic. The other four over each conic have both base projection degrees at least two by the graph classification, and hence give 24 further elliptic components on `7f`. **Status — written proof, unrefereed** for this additional count outside the graph theorem. [Quadratic conic census](../../search/low-degree/quadratic_conics_relative.json) · [Matrix match](check_configurations.py)

### A3. Fields and obstruction

**Status — written proof, independently refereed.** For the fibres, coincidence lines and Michaud–Rodgers conics the fields and obstructions are in the product-quotient review. For `2m²−2SD=√3 m(S−D)`, put `c=√3` and use `(m:S:D)=(2t+c:2+ct:t(2t+c))`. The kept forms factor as

```text
m = 2t+c
m±D = m(1±t)
m±S = (2±c)(t±1)
m±(S+D) = ±2(t+(c±1)/2)².
```

Relative to `m`, their geometric square classes span the even subsets of the four places `∞,−c/2,1,−1`. This gives rank three and four odd places, so there are eight elliptic components. The constants after division by `m` and monic normalization are squares over `M=Q(i,√3)`, using `(2±c)/2=((1±c)/2)²` and `−1=i²`. Every geometric relation is thus a square over `M(t)`. The ratio of `m+(S+D)` to `m−(S+D)` has constant square class `−1` over `Q(√3)`. Each component has field of definition `M` since its plane conic already requires `√3` and the square relation requires `i`. Conjugation and `(S,D)↦(−S−D,S)` transfer the calculation to the other five conics. A rational plane point on one signed conic is on the conjugate, so it has `m=0` or, for the displayed conic, `S=D`. Both cases are degenerate, and the same obstruction transfers under that permutation. The rational plane conic from Michaud–Rodgers is obstructed by the square class of 3 for any nonzero kept antipodal pair. Thus no curve in the graph and fibre list carries a nondegenerate rational board. [Product-quotient arithmetic](../hourglass-product/REPORT.md#5-arithmetic-obstruction-on-the-conics) · [Conic identity check](check_graphs.py)

### A4. Integral finiteness

**Status — written proof, independently refereed.** Work over a fixed number field `K₀` defining the factors, the constant group action and the identified quotient model. Remove the 40 points with nontrivial isotropy from `Z`, or their exceptional curves from `Y`. Over that open set `U`, the product map is a finite étale `G`-torsor. Take a finite set of places `𝒮₀` containing the bad places so this torsor spreads out over the corresponding ring of integers. If `P∈U(K₀)` extends into the open integral model at a place outside `𝒮₀`, pulling back the torsor gives a finite étale torsor over the local integers. Its generic class is unramified there. Thus for points with the stated reduction condition, the twists lie among the classes in `H¹(K₀,G)` unramified outside `𝒮`. Hermite–Minkowski makes that set finite, since each corresponding splitting field has degree at most 16 and bounded discriminant. The action is factorwise, so a class twists both genus-nine factors by the same cocycle through their respective actions. Faltings gives finitely many `K₀`-points on each twisted factor, and therefore finitely many images of those products. This proves finiteness for the prescribed reduction condition.

One can take `K₀` containing `i`. The possible classes are then Kummer triples in `K₀*/K₀*⁴ × (K₀*/K₀*²)²`. At places outside `𝒮` the associated valuations are divisible by `4,2,2`, respectively, by the local tame Kummer criterion. The argument bounds the set of twists that can occur. Realization requires a point on the product of the two indicated twists whose image has the given reduction condition.

For the primitive board statement use the canonical model. Away from the finitely many bad reductions, the excluded set maps to the conic `Δ=0`, where `Δ=4(S²+SD+D²)−3m²`, and the three plane points `(0:0:1),(0:1:0),(0:1:−1)`. A prime dividing none of `Δ`, `gcd(m,S)`, `gcd(m,D)`, `gcd(m,S+D)` avoids this set. The tuple is primitive so these divisibility tests use its actual reduction. The kept nonzero square hypothesis excludes the branch locus in characteristic zero by the conic obstruction and the nonzero centre. There are finitely many primitive integer representatives of any fixed projective point. This proves Theorem 4.1 with the displayed support condition. [Images of the quotient branch locus](../hourglass-product/REPORT.md#1-product-and-exact-invariant-field)

### A5. Other configurations

**Status — written proof, independently refereed.** Counting collinear triples through the chosen cell gives the three-node condition precisely on `(7a,6k)`, `(7c,6o)`, `(7f,6p)`. A grid line has at most three points so the three counts come from disjoint pairs. The named six-cell pieces have Picard number 20. [Independent orbit check](check_configurations.py) · [Refereed K3 Picard numbers](../picard-k3/REPORT.md)

**Status — written proof, independently refereed.** For `7a` use the two-row Kummer presentation with `E:y²=x³−x`. The intermediate double cover of `E×E` has branch function `x(2A)+x(2B)`. Its zeros come from `A∓iB∈E[2]` with generic order one. Pull it back by `(P,Q)↦(P+Q,i(P−Q))`, a degree-four isogeny. Put `U=2P,V=2Q`. The addition law gives `x(U+V)−x(U−V)=−4y(U)y(V)/(x(U)−x(V))²`, which is the pulled-back branch function. It therefore comes from the two independent factor covers `z²=y(2P)` and `z²=y(2Q)`. On each factor the odd divisor consists of the 16 points of `E[4]`, with poles over the origin of odd order three. The two covers have genus nine. The product maps with degree two to the pulled-back double cover, and the degrees four and two for the remaining maps give degree 16 to `7a`. The two independent sign flips, simultaneous `E[2]` translations, and a lift of simultaneous negation yield 16 automorphisms over `7a`. Choose the lift of negation inducing the correct sign on the double-cover root of the two-row presentation. [Refereed two-row model](../seven-marks/REPORT.md#1-the-birational-maps)

**Status — written proof, independently refereed.** For `7b` the graph `x(Q)=2x(P)−1` in doubled coordinates pulls back from the two abscissa lines to a connected degree-four cover. Over the first abscissa line the two quadratic branch sets are `{−1,0,1,∞}` and `{0,1/2,1,∞}`. The union has five points of inertia two, giving genus two. After the étale isogeny from the halves, every component still has genus at least two. This rules out separating the branch classes into pullbacks from two elliptic coordinates after any isogeny. Indeed, each component over the existing branch remains of genus at least two under an étale base change, whereas each support component of a separated branch divisor is an elliptic translate. This argument concerns the specified intermediate double cover of `E×E`. [Refereed two-row model](../seven-marks/REPORT.md#1-the-birational-maps)

### B. The nine-square inequality

**Status — written proof, independently refereed.** Let `C` be a geometric integral curve of genus one on the nine-square resolution, with plane image of degree `d`. Then `m_B≥1` or `2m_O≥d`. In particular `C` meets the exceptional locus.

Suppose `m_B=0` and `2m_O<d`. The half-space theorem gives `m_A=0`. The line census excludes a line image because the only genus-one line image is the centre line and it has `m_B=2`. The strict inequality for the negatively twisted quartic forces `τ|_C=0`. The cubic `ω₃` is regular along `C`, and it cannot restrict to zero by the classified cubic leaves and their lift genera. Carlson's quartic `ω₄` is regular. Its rational web leaves have no genus-one lift except possibly the centre line, already excluded. For a smooth cubic `K` in the dual pencil, projection from any grid base point `c` has degree two on `K`. At least three ramification points `q` are distinct from `c`. At each such point, the tangent contains `c`, so `q` is nonflex because a flex tangent has intersection multiplicity three at its flex. The normalization of the dual is `K` via the Gauss map, immersive at `q`. The branch at `T_q K` is transverse to `L_c` since its tangent is the dual line of `q≠c`. The section `ℓ_c` therefore has odd order there, and some other cell form is nonzero at that point. The square-root cover of the normalization ramifies. By Riemann–Hurwitz every lifted component has genus greater than one. This excludes every nonlinear leaf of `ω₄` under the hypotheses. [Refereed orders and cubic leaves](../nine-genus-one/REPORT.md) · [Refereed quartic web](../../carlson/REPORT.md) · [Line census](../surfaces-invariants/REPORT.md)

Both nonzero restrictions are constant multiples of powers of a nonzero holomorphic differential on the normalization of `C`. Thus the plane expression `Φ=M₃⁴ A/(F₄³ B)` is a nonzero constant on its tangent lift, with `A=(1−a²)(1−b²)` and `B=(1−(a+b)²)(1−(a−b)²)`. In the function field of the plane curve take `p=db/da`, `u=ap−b`. Since the curve is nonlinear, `p` is nonconstant and `du/dp=a`. Let `G` be the reduced `τ` polynomial. Differentiating `G=0` with respect to `p` shows that the contact vector field `X` of §3 is `G_a·(da/dp,1,a)` along the tangent lift. This also handles `G_a=0`, where the field vanishes along the lift. The denominator-cleared logarithmic derivative `H` vanishes there. Its elimination against `G` is valid for tangent lifts over any algebraically closed characteristic-zero field.

**Status — computer algebra / numerics only (exact).** Sage independently recomputes `Res_a(G,H)` over `Q`. It has degree 178 and 3058 terms. The 16 linear factors are `u` of multiplicity 1, `p` of multiplicity 7, `u±1,u±p` of multiplicity 13, `p±1` of multiplicity 21, and `u±p±2,u±2p±1` of multiplicity 3 each. The two remaining irreducible rational factors have degrees 8 and 44 and multiplicity one. For each, the checker reduces `r_u⁵G(−r_p/r_u,p,u)` modulo `r` and gets a nonzero remainder. [Exact Sage check](check_resultant.py)

A line in the dual plane is excluded by biduality because the original curve is nonlinear. For a geometric component of either rational factor, a dual tangent obeys `a=−r_p/r_u` at its generic point. Characteristic zero and irreducibility over `Q` give a single Galois orbit of geometric factors, and the rational polynomial being tested would vanish on every conjugate if it vanished on one. The resultant factors are separable. The same argument applies to `r_u`, which is nonzero modulo `r`. The nonzero remainders therefore exclude every geometric component without requiring absolute irreducibility. This completes the proof.

## Defects

1. The fourfold fibres belong to the quotient `Z`. The resolved surface has exceptional components of multiplicity one, so the two fibrations on `Y` have no multiple fibres in the scheme-theoretic gcd sense. [Hourglass §1](../../seven/hourglass/REPORT.md#1-set-up-geom)
2. A cancelling crossing can still be an incidence with a singular point. At a matching crossing with indices `(1,1)` the monodromy of the restricted cover over the base graph is zero, yet the graph passes through a `1/4(1,1)` point upstairs. Also the rational coincidence graphs have exactly two branch points of order two, directly contradicting the branch-count sentence in §2.1(a). The Riemann–Hurwitz formula itself holds. [Hourglass §2.1](../../seven/hourglass/REPORT.md#21-the-genus-formula)
3. The degree-three numerical comparison cannot certify no common algebraic root. The exact gcd given above repairs that step. The genus-one graph test in the subject uses a numerical equality tolerance in its map enumeration. The check here uses exact homogeneous coordinates over a cyclotomic field. [Hourglass §2.3](../../seven/hourglass/REPORT.md#23-the-list)
4. In `7b`, two `(2,2)` components describe the equation on the **abscissa** lines of the halves. On `E×E` in the halves there are four components of genus five. To see the count, take the dimension-four space of even subsets of the five branch points. On the genus-two graph the kernel of pullback is spanned by the two quadratic branch sets. Each factor's two independent classes for `[2]` map onto the resulting two-dimensional quotient, since each comes from its own four-point set and its kernel there is just that branch set. Thus the product base change of degree 16 splits into four connected degree-four étale covers of the genus-two graph. The stronger exclusion of arbitrary product domination does not follow from the branch genus argument. [Hourglass §3.3](../../seven/hourglass/REPORT.md#3-which-other-surfaces-have-such-a-structure-task-2-geom)
5. A uniform bound on the number of rational points **per twist** allows infinitely many twists to contribute. Weak Bombieri–Lang for `7f` confines the rational points to a proper closed subset, which can include curves carrying infinitely many admissible points. The graph classification does not exclude this for all curves. Both assertions of unrestricted finiteness require additional arguments. The quotient torsor used in Theorem 4.1 is defined on the complement of the exceptional locus of the resolution. [Hourglass §4](../../seven/hourglass/REPORT.md#4-rational-points-what-the-product-structure-gives-task-3-arith)
6. The projection from `c` in Lemma 3.0 can be ramified at `c` if `c` is a flex. For example, the grid centre is a flex on a smooth member of the cubic pencil. At least three of the four ramification points differ from `c`, which suffices for the proof. [Nine-square §3](../../nine/genus-one/PART2.md#3-the-resultant-route-for-τ-task-2)

## Uncertain concerns

- No exclusion is obtained here for arbitrary product domination of `7b`. The extra singularity and curve-incidence predictions for `7a` were outside the check.
- The methods here leave base curves with both projection degrees at least two outside the graph classification. The negative-curve theorem gives finiteness under its own hypothesis and does not settle the complementary singular curves. [Negative-curve review](../ns-field/REPORT.md)
- Theorem 4.1 imposes no claim that infinitely many twists actually occur from boards. The fibre classes of boards with unrestricted prime support were not determined.

## Optional suggestions

- Use the cubic resultant gcd and the cross-ratio proof in place of the Gröbner and numerical steps when restating the graph theorem.
- Specify `Z`, `Y`, or the canonical model whenever counting fibres, exceptional curves and plane images. State the degree-one condition on the base image.

## Reproduction

Run from the repository root with SageMath 10.10 and Python 3. All computations are exact and deterministic.

```sh
sage-python reviews/hourglass-curves/check_graphs.py
python3 reviews/hourglass-curves/check_configurations.py
sage-python reviews/hourglass-curves/check_resultant.py
```

`check_graphs.py` finished within 60 seconds. `check_configurations.py` took 0.4 seconds. `check_resultant.py` finished within 180 seconds. The reviewed Gröbner script and numerical root solver are not dependencies. The resultant checker reads the already reviewed numerator coefficients for `τ`.

## Statements for Lean

- The inertia kernels, characters, profile counts and three-node orbit test are finite computations. The graph bound and the degree-four contradiction reduce to arithmetic once the Riemann–Hurwitz inequality is available.
- The degree-two cross-ratio contradiction, degree-three discriminant identity and a Bézout certificate over `Q(ω)[r]` are polynomial checks. The graph-image and obstruction identities can likewise be reduced to polynomial checks over exact number fields.
- The nine-square proof can take the orders and classifications of the two webs, biduality and the resultant remainder certificate as named inputs. The differential and eliminant argument then concerns function fields of curves in characteristic zero.

## Next

1. Use the exact graph classification and Theorem 3.1 in the corresponding curve censuses. Update the source fibre statement and the restricted finiteness discussion.
2. Determine the base bidegrees of the 24 elliptic components over the six known conics outside the graph list, and test which other low-genus lifts lie in those bidegrees.
3. Apply the `7a` isogeny model to the degree-one projection question for that configuration.

