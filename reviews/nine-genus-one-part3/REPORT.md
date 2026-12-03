# Referee report on genus-one curves on the nine-square surface, Part 3

Theorems 1.1 and 1.2 hold. I checked the exceptional orders in ordinary cotangent charts and recomputed all five resultants independently. The hourglass lift genera and the bidegree corollary hold. The degree dictionary has a valid equality, with an exception to its upper bound over the distinguished conic. [Report under review](../../nine/genus-one/PART3.md)

| Claim | Verdict | Status of the corresponding citable result |
|---|---|---|
| Theorem 1.1 | Confirmed. The three eliminants and every nonlinear leaf test reproduce. | written proof, independently refereed |
| Theorem 1.2 | Confirmed. Both branches of the constant-ratio argument and both eliminants reproduce. | written proof, independently refereed |
| Hourglass lifts and Corollary 2.1 | Confirmed for geometric genera, component counts and bidegree. The multiplicity column is wrong in several rows. On the resolution the conclusion concerns nonexceptional curves. | written proof, independently refereed |
| Degree dictionary | Confirmed equality. The stated upper bound fails for the 16 noncontracted conics over $\Gamma_-$. | written proof, independently refereed |
| Survivor statement | The 2,136 witnesses reproduce. Resolving the 31 omitted cases gives 2,138 feasible pairs for the listed tests. The small orbit counts need correction. | computer algebra / numerics only |
| Poles along the conic | Confirmed the twist and the dimension 344. The degree calculation gives a limited conclusion for specified pole bounds. | written proof, independently refereed |

## Statements safe to cite

### 1. Exceptional orders and the exclusions

Let $C$ be geometrically integral of genus one on the nine-square resolution, with nonlinear plane image $\Gamma$ of degree $d$ and normalized cover degree $n$. Write $A=m_A$, $B=m_B$, $O=m_O$, $O_{12}=m_{O1}+m_{O2}$ and $O_{34}=m_{O3}+m_{O4}$. For a form twisted by $-jh$ with exceptional orders $v_P$, the restriction is a section of degree
$$
\frac n2\left(-jd-\sum_P v_P m_P\right).
$$
This uses $2h\cdot C=nd$ and $2C\cdot\sum_{x\mid P}E_x=nm_P$. A negative value forces tangential vanishing. The chart check independently verifies ordinary branch-line regularity and the following exceptional orders. The other forms are obtained by board symmetries.

| Tensor | $j$ | $A_1,A_2$ | $B_1,B_2$ | $O_1,O_2,O_3,O_4$ | Strict condition forcing zero |
|---|---:|---|---|---|---|
| $\tau$ | 1 | $-1,-1$ | $-1,-1$ | $-2,-2,-2,-2$ | $A+B+2O<d$ |
| $\beta_1$ | 0 | $-2,-2$ | $2,0$ | $-2,-2,-2,-2$ | $m_{B1}>A+O$ |
| $\omicron_{12}$ | 0 | $0,0$ | $-2,-2$ | $2,2,-2,-2$ | $O_{12}>B+O_{34}$ |
| $\gamma_1$ | 0 | $0,0$ | $0,-2$ | $-1,-1,-1,-1$ | Regular on the normalization if $O=m_{B2}=0$ |

The check uses $x_i=x_i(P)+t^2$ and $x_j=x_j(P)+st^2$ after choosing a nonzero coordinate of $P$ as affine denominator. The generic exceptional frame is $(dt,ds)$. Substituting separately in each ramified cell-line chart checks absence of poles there. The even quartics descend as the displayed numerators divided by the squares of the nine cell sections, multiplied by the character root product when nontrivial. [Projection formula and local charts](../nine-genus-one/REPORT.md#1-pole-order-and-degree-on-one-component) · [Independent check](check_resultants.py)

In the affine tangent chart $b=ap-u$ take $p=db/da$. Nonlinearity in characteristic zero ensures the chart is generic and $dp\ne0$, with $du=a\,dp$. All removed axis-cell factors are nonzero in the function field of $\Gamma$. Vanishing on the normalization upstairs implies the corresponding plane tangent polynomial vanishes along the tangent lift by separability. A simultaneous zero of two polynomials in $a$ puts $(p,u)$ on their resultant. This remains true at degree drops because the resultant is the polynomial specialization of the Sylvester determinant.

By biduality the dual of $\Gamma$ is a curve and is not a line. If its geometric equation is a factor of a rational irreducible factor $r$ of the resultant and $r_u\ne0$, the tangent identity gives $a=-r_p/r_u$ generically on that component. A rational polynomial that vanished identically on one geometric component would vanish on all its Galois conjugates. Thus a nonzero remainder modulo the primitive rational irreducible factor excludes every geometric component. If a factor depended only on $p$, its geometric components would be lines. Here all seven nonlinear factor occurrences have nonzero $r_u$. Exact factorization over $\mathbf Q$ and reduction of the cleared tangent substitution give the following checks, with each nonlinear factor of multiplicity one.

| Resultant | Total degree | Distinct linear factors | Degrees of nonlinear factors |
|---|---:|---:|---|
| $\tau,\beta_1$ | 107 | 15 | 40 |
| $\tau,\omicron_{12}$ | 70 | 15 | 4, 8 |
| $\beta_1,\beta_2$ | 168 | 19 | 40 |
| $\tau,\gamma_1$ | 55 | 15 | 16 |
| $\tau,X(\log\Phi)$, after clearing denominators | 178 | 16 | 2, 50 |

The exact resultants and factorizations use integer FLINT polynomials. The leaf test uses a nonzero remainder modulo 1009 after homogeneous Horner substitution. Gauss's lemma ensures that divisibility of the integer expression by a primitive $r$ over $\mathbf Q$ would persist after reduction, so the nonzero remainders are exact certificates of nondivisibility. For direct pairs both leaf tests fail. In the derivative pair the test against $\tau$ suffices. **Status of finite calculation: computer algebra / numerics only.** [Reproduction and assertions](check_resultants.py)

**Theorem 1.1, written proof, independently refereed.** If $A+B+2O<d$, then $m_{Bi}\le A+O$ for each $i$, and $|O_{12}-O_{34}|\le B$. The two inequalities $m_{Bi}>A+O$ cannot hold together even without the hypothesis on $d$. In each contradiction two of the listed tensors vanish, and the respective resultant has no eligible dual component. The checks include invariance of the web of $\tau$ under the needed symmetries. [Original statement](../../nine/genus-one/PART3.md#1-pair-resultants-and-their-consequences-task-1)

**Theorem 1.2, written proof, independently refereed.** If $O=m_{B2}=0$ then $A+m_{B1}=d$, and similarly with the two B points exchanged. Under the contrary strict inequality, a line image is excluded because the only genus-one line image is the centre line and it contains $B_2$. The form $\tau$ then vanishes. The regular restrictions of $\gamma_1,\omega_4$ are constant multiples of a fourth power of a holomorphic 1-form, and $\omega_4$ gives a nonzero restriction by the earlier quartic-leaf argument. If $\gamma_1$ vanishes use the direct resultant. Otherwise let $C_4,F_4$ denote the reduced tangent numerators of $\gamma_1,\omega_4$, respectively. For $L_\pm=1-(a\pm b)^2$ the two root factors of the character of $\gamma_1$ square to $L_+$ in this chart, and comparison of the denominators gives
$$
\Phi=\frac{\gamma_1^2}{\omega_4^2}=\frac{C_4^2}{F_4^2 L_+ L_-^2}.
$$
Here the ratio means the ratio of the two evaluations in the tangent direction. It is constant and nonzero. On $G=f_\tau=0$, differentiation with respect to $p$ shows that
$$
X=G_a(\partial_p+a\partial_u)-(G_p+aG_u)\partial_a
$$
restricts to $G_a(da/dp,1,a)$ along the tangent lift. This also covers $G_a=0$, where $X$ evaluates to zero. Clearing the logarithmic derivative gives the last resultant, excluded by the leaf test. This proves $A+m_{B1}\ge d$. The centre-line Bézout inequality gives the reverse inequality and says that the total intersection is exhausted at $A_1,A_2,B_1$. [Quartic leaf exclusion](../hourglass-curves/REPORT.md#b-the-nine-square-inequality) · [Original statement](../../nine/genus-one/PART3.md#1-pair-resultants-and-their-consequences-task-1)

### 2. Hourglass lifts

**Status: computer algebra / numerics only (exact).** The following table corrects the triple point incidences for the hourglass releasing $(1,-1),(-1,1)$. Each listed plane curve is smooth, so every stated plane multiplicity is one. The reflected results follow by $D\mapsto-D$. The independent computation intersects each conic with all cell lines over the exact algebraic numbers and reads parity at each projective intersection, without using the given rational parametrizations. For the branch line $m=0$ the zero cell is dropped from the reduced generic cover.

| Plane image | On hourglass, $(b,r)$ and genus | On nine squares, $(b,r)$ and genus | Nine-square components | Triple points on plane image |
|---|---|---|---:|---|
| $m=0$ | $(3,2),0$ | $(4,3),1$ | 16 | $A_1,A_2,B_1,B_2$ |
| $S=0$ | $(3,2),0$ | $(3,2),0$ | 64 | $A_2,O_3,O_4$ |
| $D=0$ | $(3,2),0$ | $(3,2),0$ | 64 | $A_1,O_1,O_2$ |
| $S+D=0$ | $(3,2),0$ | $(5,4),5$ | 16 | $B_1$ |
| $\Gamma_-:4(S^2+SD+D^2)=3m^2$ | $(2,1),0$ | $(6,3),5$ | 32 | none |
| $C_A^\pm$ | $(4,3),1$ | $(8,5),33$ | 8 each | $A_1,A_2$ |
| $C_B^\pm$ | $(4,3),1$ | $(8,5),33$ | 8 each | $A_2,B_1$ |
| $C_C^\pm$ | $(4,3),1$ | $(8,5),33$ | 8 each | $A_1,B_1$ |

For these rational plane bases the parity vectors modulo the all-ones vector generate all square-class relations geometrically, since an even divisor on $\mathbf P^1$ is a constant times a square. Thus the group rank and number of odd places give the genus by Riemann–Hurwitz. The sign deck group acts transitively on the curves dominating each plane image. This is geometric sign conjugacy. In particular every genus-one hourglass component over the six signed conics, including the 24 outside the graph list, has only genus-33 components above it on the nine-square surface. [Independent branch counts](check_lifts.py) · [Refereed graph list and further components](../hourglass-curves/REPORT.md#scope-of-the-conic-count)

**Corollary 2.1, written proof, independently refereed.** A geometric integral curve of genus at most one on the canonical nine-square surface other than the 128 rational conics and the 16 elliptic curves over $m=0$ has, on each hourglass, base image with both projection degrees at least two. The canonical maps to the seven-square models are finite, so the image still has genus at most one by normalization and Riemann–Hurwitz. Its strict transform on the resolved hourglass either maps to a base point, to a fibre, or to a curve with two positive projection degrees. The contracted $(-4)$-curves on the hourglass model map to $\Gamma_-$ in the plane, already ruled out by the lift table. Its $(-2)$-curves are over points of the canonical models. The fibre list and the classification of degree-one projections exhaust the cases of a zero or one projection degree. The lift table leaves just the stated conics and centre-line curves in those cases. On the nine-square resolution the 256 nodal exceptionals are outside this statement. [Refereed fibre and graph proof](../hourglass-curves/REPORT.md#a2-base-graphs-and-their-components)

### 3. Corrected degree dictionary

**Status: written proof, independently refereed.** Write $\mu:Y_{\rm hg}\to\mathbf P^1\times\mathbf P^1$ for the resolved product quotient and $\pi:Y_{\rm hg}\to\mathbf P^2$ for the plane map. For a curve $Y$ dominating $\Gamma$ and with one-dimensional base image, let $E$ be the sum of the 16 exceptional $(-4)$-curves, $e=Y\cdot E$, and $g_Y,a,b,n_7,d$ as in Part 3. Then
$$
n_7d=2g_Y(a+b)-e.
$$
The finite quotient over the product base has inertia four at the four branch fibres in each direction. The ramification formula on the quotient gives $K\equiv\mu^*(F_1+F_2)$ there, since $-2+4(1-1/4)=1$ in each direction. The resolutions of its scalar order-four quotient points contribute discrepancies $-1/2$ by adjunction, and the 24 ordinary nodes are crepant. On the canonical seven-square model $K=h$ and $\pi^*H=2h$. Intersecting both canonical class expressions with $Y$ gives the equality. The pullback identity also works for a contracted $(-4)$-curve using zero for both projection degrees, with $e=-4$ in that case.

If $\Gamma\ne\Gamma_-$, then $0\le e\le2n_7d$. Indeed $\pi^*\Gamma_-$ is effective and contains $E$, and $Y$ is not a component of it. Hence $Y\cdot E\le Y\cdot\pi^*\Gamma_-=2n_7d$. This argument excludes exactly the use of effective-intersection positivity when $Y$ is itself a component of the conic pullback. The noncontracted conics over $\Gamma_-$ have $(a,b)=(1,1)$, $g_Y=4$, $n_7=2$, and $d=2$. Thus $e=12$ and $2n_7d=8$. They directly refute the bound as printed.

If $N$ is the sum of the 24 $(-2)$-curves, the pullback of a branch fibre on the resolved product quotient is $4\widetilde\Phi+E_b+2N_b$, with $E_b,N_b$ the exceptional sums over the corresponding crossings. The local base coordinate is $s^4$, so it has order one on the exceptional over scalar order four, and order two over scalar order two. On the resolution the centre-line pullback is $2\sum\widetilde\Phi+2N$. This follows also from the plane radial coordinate's order two on each nodal exceptional. Over other points the finite branch map gives order two on the reduced centre-line curves. Node passages are correctly counted by $Y\cdot N=(n_7/2)(m_{A1}+m_{A2}+m_{B1})$ for curves dominating $\Gamma$. The point $B_2$ is smooth on this hourglass and lies **on** the grid, since $m=0$ there. The four O points are smooth and off the grid. [Local quotient types and contracted conics](../hourglass-product/REPORT.md#2-curves-and-the-finite-maps)

### 4. Numerical survivors

**Status: computer algebra / numerics only.** These are vectors satisfying (M), (B), (T7), (T3), (P), (H) of §1.3. I verified the 2,136 witnesses among the 2,167 relaxed pairs and the survival of every $6\le d\le152$. For the 31 pairs without a heuristic witness, 27 are impossible using the minimum sum of eight integer squares subject to an upper bound $d$ on the sum of the first four entries, and the inequality $2S_1\le5d$. The first bound follows from the centre-line Bézout inequality and is attained by dividing the first four and last four entries as equally as possible within each group. When $S_1>2d$ the minimum occurs at first-four sum $d$. For the second bound, add the centre-line bound $A+B\le d$, the two axis bounds yielding $A+O\le2d$, and the four diagonal bounds yielding $B+O\le2d$.

The continuous version of these bounds excludes exactly nine pairs, matching Part 2. Only six of the nine have $S_1/d>5/2$. Exhaustive enumeration of the four cases left by the integer bound excludes $(6,15)$ and $(9,22)$ and supplies two new witnesses:

| $(d,S_1)$ | $(A_1,A_2;B_1,B_2;O_1,O_2,O_3,O_4)$ |
|---|---|
| $(7,17)$ | $(0,3;2,2;3,3,2,2)$ |
| $(15,32)$ | $(3,4;4,4;4,4,4,5)$ |

Thus exactly **2,138** pairs satisfy the listed tests and 29 are impossible. This is a numerical feasibility statement. The four-odd-entry bound already limits a different relaxation, imposing that additional condition, to 2,125 pairs. [Integer search](check_survivors.py) · [Four-odd-entry bound](../differentials/REPORT.md#5-nine-square-genus-one-filter)

The labelled small cases independently agree with the source filters. The orbit counts change under the actual board $D_4$ action:

| $(d,S_1)$ | Labelled vectors | Source classes | Classes under board $D_4$ |
|---|---:|---:|---:|
| $(6,2)$ | 8 | 2 | 1 |
| $(6,3)$ | 50 | 14 | 10 |
| $(7,3)$ | 30 | 9 | 6 |
| $(6,4)$ | 172 | 49 | 32 |
| $(7,4)$ | 148 | 43 | 28 |

In particular the simultaneous sign change $(x_1,x_2)\mapsto(-x_1,-x_2)$ fixes $B_2$ and exchanges $O_3,O_4$, identifying the two source representatives for $(6,2)$. The source generator labelled $x_1\mapsto-x_1$ swaps both O pairs as well as the B pair. The actual sign change of $x_1$ fixes $O_3,O_4$. The check derives the permutation action directly from coordinates. Each surviving vector for $(6,2)$ or $(7,3)$ has $A+B+2O<d$, so it lies in the numerical region forcing the $\tau$ web. [Independent tests](check_survivors.py) · [Four-odd-entry bound](../differentials/REPORT.md#5-nine-square-genus-one-filter)

### 5. Conic poles and degree balance

**Status: written proof, independently refereed.** Both conics miss the eight plane triple points and are generically outside the branch lines. Their full pullback divisors are reduced. Since $\pi^*H=2h$, a conic equation gives a divisor of class $4h$. Multiplication by its $k$th power therefore identifies the space allowing pole order at most $k$ along its full pullback with the positively twisted reflexive sheaf, keeping the node conditions unchanged.

For $7f$ the characteristic-zero space of quadratic differentials off the nodes with at most a simple pole along that divisor and no extra twist has dimension **344**. The modular rank is an upper bound and the following Euler-characteristic calculation supplies a matching lower bound. Construct a smooth fourfold quasi-étale cover $Q\to X_{\rm hg}$ using the two independent double covers branched at pairs of full node fibres $(A_1,A_2)$ and $(A_2,B_1)$. At every node the nontrivial local inertia is of order two, so the normalized fibre product is smooth. Away from the nodes it is étale. Its canonical class is ample, with $K_Q^2=64$, $c_2(Q)=4(80-24\cdot 3/2)=176$ and $\chi(\mathcal O_Q)=20$. Riemann–Roch on $Q$ gives
$$
\chi(Q,S^2\Omega_Q(nK_Q))=60+64-4\cdot176+96(n+n^2).
$$
Over each of the 24 nodes are two points, each fixed by exactly one nonidentity involution. Its trace on the symmetric square is 3 with denominator 4 in holomorphic Lefschetz. Taking invariants thus adds $48\cdot3/4$ before division by four. The resulting reflexive Euler characteristic on $X_{\rm hg}$ is $-136+24n+24n^2$, equal to 344 at $n=4$. For $n>0$, $H^2$ upstairs vanishes by Serre duality and canonical polystability, since $S^2T_Q((1-n)K_Q)$ has negative slope. The invariant summand also has $H^2=0$. Hence $h^0\ge344$ at $n=4$. A modular upper bound of 155 at $n=3$ gives $152\le h^0\le155$ by the same argument. [Independent coefficient ranks](check_poles.py) · [Node-cover construction](../surfaces-invariants-part2/REPORT.md)

A candidate quadratic differential twisted by $-jh$ and allowing a pole of order $k$ on the full conic pullback gives, on the normalization of a curve outside the polar components, a line bundle of degree
$$
4g-4 + (4k-j)(n/2)d + \sum_P p_P\,Y\cdot E_P .
$$
Here $p_P$ are the exceptional pole allowances, including negative values for imposed zeros. For $k=j=1$ the full conic allowance contributes $3(n/2)d$. With nonnegative node allowances this cannot force vanishing on a genus-one curve. In genus zero one must include $-4$, and this particular full bound stays nonnegative on the hourglass away from the pole divisor because its canonical model has no lines and $h\cdot Y\ge2$ for a nonexceptional curve. For poles supported only on the 16 contracted conics use $Y\cdot E$ in place of the full conic degree. Counting components does not bound the contribution at half of the full intersection number. The sentence excluding all vanishing arguments from every differential is stronger than the calculation. More restrictive individual orders or local zeros would change the balance.

The seven product forms arise by using the factor splitting of holomorphic forms and replacing the exterior product by the symmetric product on the invariant mixed-factor space. This gives independent quadratic tensors, regular on the smooth part of the product quotient. A local invariant quadratic tensor has at most a simple pole after resolving each scalar order-four point: invariance forces its lowest coefficient order to be at least two in the covering coordinates and the radial term is then of order at least $-1$ in the quotient parameter. The analogous calculation at scalar order two also gives at most a simple pole. Their pole supports on the resolved seven-square model are contained in the 16 $(-4)$-curves and the 24 nodal exceptionals. Nonzero tensors with poles on those 16 conic components and no poles on the other 16 cannot be sign eigenvectors, by sign transitivity. [Product model and local action](../hourglass-product/REPORT.md)

## Defects

1. **§2.2 includes a counterexample to its bound.** Restrict $0\le e\le2n_7d$ to curves with $\Gamma\ne\Gamma_-$. The noncontracted conics over $\Gamma_-$ give $12>8$. Include the omitted nodal terms in the pullback formulas and move $B_2$ onto the smooth part of the grid.
2. **§2.1 has incorrect plane multiplicities.** The helper selects its first two nonzero equations for the ideal of a point. At $B_1,B_2$ those equations are dependent, each a multiple of $m$, so it counts every intersection with the centre line as an incidence at each B point. Compute rank-two point ideals or directly evaluate the smooth plane equations. The branch and genus calculations do not use that helper.
3. **§1.3 uses the wrong orbit action and overstates its filter.** Replace the small orbit counts by the coordinate-derived counts above. The exact feasibility result for the named tests is 2,138 pairs. Keep parity separate unless it is actually imposed. In the Part 2 cross-reference distinguish the six exclusions by $S_1/d>5/2$ from the three additional exclusions using the continuous minimum.
4. **§3.3 omits the normalization genus term and uses a component-count proxy for degree.** Apply the actual intersection with the pole divisor. A nonnegative upper-allowance degree only means that particular line-bundle estimate fails to prove vanishing. For the count with negative twist give its modular status or add a characteristic-zero lower certificate.

## Uncertain concerns and optional suggestions

- I checked the small counts using the named conditions, the large total by validating the produced witnesses independently, and the remaining cases by sharp lower bounds and exhaustive search. Realizing any such vector by a plane curve is outside the check.
- Part 3 provides no bidegree exclusion beyond the projection-degree-one classification. The statement that the combined methods cannot exclude any further bidegree region should be phrased as a description of the current deduction, since the displayed equality is only one part of the local contact data.
- The lattice-enumeration specification was outside these five claims. In particular this review does not certify a lattice search or its feasibility.

## Reproduction

Run from the repository root. The first script uses integer FLINT resultants and factorization and good-characteristic remainder certificates. The next computes geometric intersection orders over exact algebraic numbers in Sage. The last two use exact modular coefficient ranks and integer inequalities, respectively.

```sh
.venv/bin/python -B reviews/nine-genus-one-part3/check_resultants.py
sage-python -B reviews/nine-genus-one-part3/check_lifts.py
.venv/bin/python -B reviews/nine-genus-one-part3/check_poles.py
.venv/bin/python -B reviews/nine-genus-one-part3/check_survivors.py --counts
```

The finite order computations, resultant divisibilities, dual substitution certificates and point incidence tables are direct candidates for Lean. Treat biduality, the ramified canonical divisor formula and the invariant Euler-characteristic calculation as named geometric inputs.

## On resumption

1. Keep Theorems 1.1 and 1.2 with the signed restriction degrees and the geometric dual-component argument above. Use the corrected triple-point column, restrict the bound on $e$ away from $\Gamma_-$, and include the nodal terms of the resolved fibres.
2. Replace the heuristic survivor count by 2,138 for the stated tests and correct the board orbit counts. The joint census with the parity and local branch constraints, and realization of the surviving multiplicity vectors, were not checked.
3. Cite 344 for the full simple-conic-pole quadratic space. The exact characteristic-zero dimension for the extra twist $-h$, individual exceptional-order filtrations of the conic-pole forms, and any resulting sharper vanishing argument were not checked. The lattice enumeration and the remaining hourglass cases with both projection degrees at least two remain open here.
