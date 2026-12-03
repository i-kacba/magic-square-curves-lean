# Referee report on the quotients, part 2

The case-1 Mordell–Weil rank over $\mathbf Q(p)$ is **exactly one**. Specialization at $p=11$ is injective, and the known section generates modulo torsion. This removes the rank and generator hypotheses from the description of sections. The tested branch numbers still cover only the first three odd multiples.

| Claim in [Part 2](../../surfaces/quotients/PART2.md) | Verdict |
| --- | --- |
| 1. Seven-line quotients and five fibrations | **Confirmed with stated caveats.** The five degree-four quotients of `7b` ramify over eight geometric quotient singularities above two plane crossings. Proposition 11(c) and the fibre description need a curve/model qualification. |
| 2. Normal form for `7b` | **Confirmed with stated caveats.** The bijection concerns plane boards up to common scaling. Root-coordinate points also record signs. The same open conditions must be imposed in both directions. |
| 3. Sections and Bremner's fibre | **Confirmed and strengthened.** Rank one and generation modulo torsion are unconditional. Bremner's point is independent of the specialized generator. The branch test covers $\pm R_1,\pm3R_1,\pm5R_1$. |
| 4. Bidouble-cover census | **Confirmed with stated caveats.** All 175,728 cases independently reproduce. The algorithm counts on the rational normalization. The plane degree bound of 16 can be replaced by 8. |
| 5. Local and Galois obstructions | **Confirmed with stated caveats.** The local statement applies on a rational branch or wherever the identity can be evaluated. An independent census of the real slopes suffices to confirm Corollary 15. |
| 6. Genus-one quartic on `7g` | **Confirmed.** An explicit class-2 identity over the rational normalization gives the obstruction, including at the removable affine pole. |

The strengthened rank, generator and quartic identity arguments have status `written proof, unrefereed`. The referee verdict concerns the original statements.

## Statements safe to cite

### 1. Seven-line quotients and their fibrations

**Status: written proof, independently refereed.** Work in Bremner's board coordinates, with released cells $(-1,0),(-1,1)$. For a character subspace $W$, the map $X_A\to Y_W$ is étale at a point exactly when the crossing inertia injects into the quotient, equivalently when the space of character restrictions to the incident lines has full dimension. This is the stabilizer test for the deck subgroup acting on $X_A$, including at singular points.

For a degree-four seven-line K3 quotient, let $L_1=\{M,a_1,a_2\}$ and $L_2=\{M,b_1,b_2\}$ be the triples at the two Q4 plane crossings. Then $W$ is the kernel of the two independent parities $T\mapsto |T\cap L_j|\bmod2$ in the six-dimensional even-character group. The two missing characters $\{M,a_1\},\{M,b_1\}$ have images $(0,1)$ and $(1,0)$ and give the two square-root generators. The $u$-pencil ratio is $M/a_1$, and the $v$-pencil ratio is $M/b_1$.

There are four triple crossings for Bremner's seven cells and five unordered pairs with a common cell. Taking these parity kernels gives the five degree-four seven-line K3 quotients. In each case restriction has dimension two at either chosen triple and full dimension at every other crossing. Each chosen plane crossing has $2^{4-2}=4$ points of type $\tfrac14(1,1)$ on the normal quotient $Y_W$, for eight in total. The relative map ramifies over these eight points. The rank-three seven-line K3 quotients can also ramify at other crossings. [Local catalogue and first review](../quotients/REPORT.md)

After the elementary transform from the plane to the product of the pencils, the two generator classes reduce to constant multiples of $u-u_M$ and $v-v_M$ on the affine chart with $u=-p^2,v=-q^2$. The alternative expressions divide by $u,v$, which are constant times squares on the quotient. The branch support on the normalization of the minimal K3 model in the $X_A$ field consists of the odd-multiplicity components in the indicated fibres. Each specified plane-pencil value splits into two geometric values on its Stein base (one degree-two base divisor per pencil in the five models over $\mathbf Q$). The poles at infinity in $p,q$ have even order. For curves contained in a branch divisor, use the local inertia of the normalized surface map, since a radicand can restrict identically to zero or fail to define a function there. On a section of the $p$-fibration the base class has its two forced branch points. The other class adds only those odd points off this pair.

**Status: computer algebra / numerics only** for the exact fibre tables and the specialized ranks. A generic quotient fibre over its Stein base is an eightfold elementary 2-cover of the $v$-line with inertia at $b_1,b_2,c_1,c_2$. The product character on those four gives the elliptic double cover used for the cubic computation. Its residual degree-four map is étale with deck group $(\mathbf Z/2)^2$. Over an algebraic closure, after choosing an origin it is an isogeny with full 2-torsion kernel on the source. Its map of Jacobians therefore factors as multiplication by two followed by an isomorphism over the ground function field. This justifies using the singular fibre types of this particular cubic for the quotient fibration.

The discriminant and $c_4$ tests on the cubic give the following table. All bad fibres are multiplicative, with Euler number 24 in every case. The geometric rank bounds then follow from Shioda–Tate. The rank and order of the point in the last column refer to the smooth elliptic fibre of the displayed cubic, with its point at infinity as origin.

| Cases | Geometric bad fibres | Geometric MW upper bound | Bremner cubic fibre |
| --- | --- | ---: | --- |
| 1, 3, 4 | $4I_4+4I_2$ | 2 | Rank 2, point of infinite order |
| 2, 5 | $2I_4+8I_2$ | 4 | Rank 4, point of infinite order |

### 2. The normal form is a bijection of plane boards on an open chart

**Status: written proof, independently refereed.** In case 1 the inverse formulas are
$$
m=1+P(Q-1),\qquad S=(1-P)(2Q-1),\qquad D=(1-Q)(2-P).
$$
They give all seven displayed cell forms exactly. Conversely put $P=(m-S-D)/(m-D)$ and $Q=(m+S)/(m+S+D)$, with the denominators nonzero. The resulting triple differs from the original by one common factor. If the original is scaled so the seven cells are rational squares, $P,Q,2-P$ are ratios of squares, and the factor multiplying the normalized coordinates is $(m+S+D)/(2-P)$, a nonzero rational square. Thus all six of the claimed functions are squares. In the converse direction their square values immediately make the seven displayed cells squares. A rational square cannot equal 2 or $1/2$, so the square conditions already force $2-P$ and $2Q-1$ nonzero. The stated extra condition $D\ne0$ corresponds to $Q\ne1$. For example, $P=Q=1$ satisfies all six square conditions but represents $D=0$.

The correspondence is bijective after forgetting root signs. Above a nonzero seven-cell board there are $2^6$ projective root-coordinate points. The bidouble presentation retains the signed roots $p,t_1,q,t_2,r,s$ of the six functions, with $p^2+t_1^2=2$ and $2q^2-t_2^2=1$. In the order of the seven cell forms in §3.3 the roots are $(pt_2,t_2,r,s,t_1t_2,qt_1,t_1)$. After scaling the squared entries to the normalized chart, choose the common sign of the projective roots so that the fifth root equals the product of the second and seventh. This recovers the signed variables uniquely on the chart. The two conic parametrizations are birational, with inverses $a=(t_1-p)/(2-p-t_1)$ and $b=2(q-t_2)/(2q-t_2-1)$ for the displayed $p,q$ and companions $t_1=(a^2+2a-1)/(a^2+1)$, $t_2=(b^2-4b+2)/(b^2-2)$. The excluded chart is smaller than the full degeneracy locus. To require a nondegenerate board, remove the pullback of all 17 zero and coincidence lines separately.

**Status: computer algebra / numerics only** for the exact board check. At $P=(289/205)^2$, $Q=(373/527)^2$, the six positive roots are $289/205,373/527,23/205,23/527,115/1271,2599/21607$. The resulting triple is $(180625,-41496,138600)$ times $23^2/(205^2\cdot527^2)$.

### 3. The case-1 section group

**Status: written proof, unrefereed.** In the monic model the Weierstrass coordinates are $x=acT,\ y_{\rm mon}=ac\,y$, with roots $e_1=0,e_2=2(p^2-1)^2,e_3=p^2(2p^2-3)$. The degree-four map from $D_p$ is étale with full 2-torsion as its deck group. Use $(q,r,s)=(1,1,1)$ as the origin on $D_p$. The map to $E$ is then multiplication by two under the resulting identification with $E$, followed by translation by $R_1$. The images of the rational sections are exactly $R_1+2E(\mathbf Q(p))$.

At $p=11$, every nonconstant square-free divisor in $\mathbf Z[p]$ of any product $(e_i-e_j)(e_i-e_k)$ has nonsquare specialization. All possible prime or primitive irreducible factors up to sign are $2,p,p-1,p+1,2p^2-3,p^2-2$. Their square classes at 11 are represented by $2,11,10,3,239,119$, independent by the valuations at $2,11,5,3,239,7$. A negative sign cannot make a positive value a square. Thus Gusić–Tadić gives injectivity at $11$. PARI returns matching rigorous rank bounds $1,1$ and torsion order four for that specialization. The specialization at $7$ fails this sufficient criterion: $2(p+1)$ is a square-free divisor of the root-difference product at $e_2$, and evaluates to $16$. [Gusić–Tadić, Theorem 1.1](https://arxiv.org/abs/1409.7189)

The height of $R_1=(2p^2(p^2-1),2p^2(p^2-1))$ on the elliptic K3 is $1/2$. It is disjoint from the zero section in the minimal charts. At $p=0,\pm1,\infty$ the colliding roots have separation of order two. In local nodal coordinates the order of the section's displacement from the double root, capped at two, gives the component index up to inversion. Indeed the node has local equation $uv=t^4$ up to units, and these two coordinates are the linear combinations of $y$ and the displacement with unit coefficients to leading order. Thus the component indices are $2,1$ or $3$, $1$ or $3$, and $2$ respectively. At the four $I_2$ fibres the section is smooth on the Weierstrass cubic and contributes zero. Shioda's height formula gives $4-(1+3/4+3/4+1)=1/2$. The section is nontorsion, and the same formula puts every height in $\tfrac14\mathbf Z$. A nontrivial multiple of an infinite-order point has height at least one, so $R_1$ is primitive modulo torsion. By injectivity at $11$ and the full two-torsion, the torsion subgroup over $\mathbf Q(p)$ is $(\mathbf Z/2)^2$. Consequently all section images are precisely the odd multiples of $R_1$. Each image section has the four sign preimages allowed by the product $qrs$.

**Status: computer algebra / numerics only** for the exact branch and independence certificates. Substitution of the first three odd multiples yields branch counts $2,6,14$ on $\mathbf P^1_p$. The sign of a multiple does not change $q^2$. The count of 2 occurs over the degenerate line $D=0$. On Bremner's fibre PARI certifies rank two and torsion order four. After reduction at 11 and 29, multiplying by $\#E(\mathbf F_l)/3$ gives nonzero order-three points with the relations $R_0=-R_1$ and $R_0=R_1$, respectively, for the displayed choices of signs. No nonzero pair of coefficients modulo 3 can be a relation at both primes. A primitive integral relation modulo rational torsion would give such a pair, since the maps to order three kill the prime-to-three rational torsion. Thus the points are independent and no section of the case-1 fibration defined over $\mathbf Q$ contains Bremner's point. The branch count for higher odd multiples remains unproved. The points $\pm Z_0$ with $T=1/2$ are sections on $E$. Their defining value $q^2=1/2$ prevents rational $q$-sections of the genus-one model above them. [Exact audit](check.py)

### 4. Bounded census of bidegree-(1,1) graphs

**Status: computer algebra / numerics only.** A primitive integer matrix $(k,l,m,n)$ of nonzero determinant represents exactly one graph $b=(ka+l)/(ma+n)$, up to simultaneous sign. Projection to $a$ is an isomorphism of its graph, so $\mathbf P^1_a$ is the actual normalization. The denominators of both radicands are squares. The finite branch number is the degree of the union of their odd polynomial divisors, and infinity appears if either polynomial has odd degree. Factoring into square-free parts and subtracting the degree of their gcd computes the union over the algebraic closure.

The full independent run gives $4,120,180,175424$ cases with branch counts $4,8,12,16$, respectively. At bound two the counts are $4,2,4,214$. The four graphs with branch count 4 have matrices $(0,2,-1,1),(1,-1,0,-1),(1,1,1,0),(2,0,1,1)$ with this sign convention. All satisfy $S+D=1-PQ=0$ in the normalized chart. The graph $b=a$ has count 16. The projective plane map on any of the graphs has homogeneous coordinates of degree at most eight in $a$ (bidegree $(4,4)$ before restriction). Its plane image therefore has degree at most eight. Cancelling common factors, or a many-to-one plane map, can lower that bound. The branch computation is on the intermediate graph where the bidouble cover is defined. [Independent census](check_census.py)

### 5. Rational and local obstructions in the Kummer census

**Status: written proof, independently refereed.** After a common rational scaling a square board has all kept entries equal to a common scalar times squares. The even cell product in Proposition 13 is therefore a square in every local field. Where the product is nonzero and the identity evaluates, a negative constant is excluded over $\mathbf R$ and the constant 2 over $\mathbf Q_2$. If the proof uses the function field of a singular plane curve, formulate this on its normalization or away from its singular points. The finite exceptions do not affect the census finiteness consequence.

For Theorem 14, any rational board with nonzero progression difference gives a rational pair of halves on the congruent-number twist, by full 2-descent. A plane image with imaginary slope $\phi_1/\phi_0$ lifts to sign variants of a translate with slope $(n_0,i n_1)$, where $n_j$ are nonzero integers and the translates remain torsion. To see the claim about all preimages, use the independent sign choices on the two elliptic coordinates and take inverse images by $[2]\times[2]$. Complex conjugation fixes the rational pair and negates CM by $i$. It follows that $s-\bar s$ and $s+\bar s$ are torsion, so $s$ is torsion. Rational torsion on the twist is exactly its full two-torsion. One proof counts at good primes $p\equiv3\bmod4$, where the order is $p+1$ by pairing $x$ with $-x$. Dirichlet's theorem supplies such primes avoiding $-1\bmod\ell$ for each odd prime $\ell$ and primes $p\equiv3\bmod8$ to bound the 2-part by four. Thus $x(2Q)$ cannot be finite, a contradiction on the nonzero-difference chart.

**Status: written proof, independently refereed** for Corollary 15, with an exact finite verification. If a slope is in neither $\mathbf Q$ nor $i\mathbf Q$, complex conjugation changes its subgroup up to the independent sign actions, so the two plane images are distinct and have finite intersection. Imaginary slopes use Theorem 14. For real slopes one can normalize each coprime Gaussian pair to coprime positive integers up to the separate signs and the common unit. The independent enumeration uses the duplication and triplication formulas on the elliptic $x$-line, all 16 twists through norm sum 14, and the untwisted cases through 18. Of the 456 configuration cases, the only nondegenerate hits are the four realizations of $XX'=-1$ on `7a`. They have branch count four and the real obstruction. The larger-branch cases have genus at least two on every geometric lift and Faltings gives finiteness over a field of definition. This proof of finiteness does not require rerunning the larger complex-slope census, or an accounting of all its low-genus hits. [Rational-slope census](check_rational_slopes.py)

The correction to the original census uses $w=x(2s)$, the actual plane normalization by Gaussian Bézout: equality of two generic images lifts to sign choices, the mixed signs force a torsion condition, and the common sign forces the source elliptic points to agree up to sign. This works with 2-torsion shifts since those shifts equal their negatives. For the known `7d` quartic the parameter $X$ is birational and the branch support is $\{0,1,-1\}$. The corrected column factors and resultant factor selection also match the first referee's requests. The current Part 1 computes catalogue rows and special bases using consistent representatives, distinguishes the degree bounds for seven-line K3 and Enriques quotients, qualifies étale pullbacks and symmetric translates, and uses the classical orbifold multiplicity. [First review](../quotients/REPORT.md) · [Corrected Part 1](../../surfaces/quotients/REPORT.md)

### 6. The genus-one quartic on `7g`

**Status: written proof, independently refereed** for the genus and obstruction of Proposition 16. Write $x=X,z=X'$ and $f=x^3-x$. The discriminant of the stated quadratic in $z$ is $-96f$. With
$$
w=\big((x+2)^2z+(x-2)(2x+1)\big)/12
$$
its function field is $\mathbf Q(x,w)$ with $w^2=-f/6$. The cubic is square-free, so the quartic is geometrically integral with genus-one normalization. Over $\mathbf Q(\sqrt{-6})$ take $y=\sqrt{-6}\,w$ and $R=(-2,\sqrt{-6})$. The expression for $z$ is the addition formula for $x((x,y)+R)$. Each of $x-e,z-e$ for $e=0,\pm1$ has even divisor by the divisor of the 2-torsion coordinate function and its translate. The remaining cell ratio is $(x+z-2)/2$, which is a constant times a square by the chord identity. Thus every geometric normalized lift is étale over the genus-one normalization and has genus one.

The class-2 obstruction can be read directly over $\mathbf Q$:
$$
(x-1)x(x+1)\,(x+z-2)/2
 = 2\left(\frac{3w(w-1)}{x+2}\right)^2 .
$$
This is the product of three progression cells and the seventh cell, divided by the fourth power of the common difference $S$. At $x=-2$ with finite $z$ the affine quartic gives $z=-25/24$ and is smooth ($\partial/\partial z=24$), so the identity evaluates there on its normalization by removing the pole. Every affine point elsewhere is also smooth, since the discriminant has simple zeros away from $x=-2$. In the nonzero-entry chart the left side must be a nonzero square, which contradicts the local class of 2 over $\mathbf Q_2$. The points at $S=0$ are outside the nondegenerate chart. The proof gives this example and makes no exhaustiveness claim for arbitrary translates.

## Defects requiring correction

1. **Relative branch locus and fibre models.** Replace “two points of type Q4” by eight geometric Q4 points over two plane crossings in each degree-four `7b` quotient. State Propositions 11(b,c) as function-field and normalized-pullback statements. A radicand whose restriction is zero or undefined has no function-field square class on the curve. Use the actual Stein base and odd multiplicity on the K3 model. [Part 2, §3.1](../../surfaces/quotients/PART2.md#31-structure)
2. **Proposition 12.** Add $Q\ne1$ for the chart with $D\ne0$, or enlarge the board-side chart by allowing $D=0$ throughout. A pair $(P,Q)$ records a plane board up to scale, so the pointwise formulation for $X_{7b}$ must retain root signs. [Part 2, §3.3](../../surfaces/quotients/PART2.md#33-a-normal-form-for-7b)
3. **Case-1 sections.** Replace the injectivity hypothesis at 7 by the certificate at 11 and add the primitivity argument. The $T=1/2$ sections live on $E$. Limit the branch count and low-genus exclusion to the tested multiples. [Part 2, §§3.4–3.5](../../surfaces/quotients/PART2.md#34-sections-of-the-normal-form-fibration)
4. **Census plane degree.** The map restricted to each bidegree-(1,1) graph has coordinate degree at most eight, so citing 16 as an attained degree overstates its range. [Part 2, §3.5](../../surfaces/quotients/PART2.md#35-the-mordell-weil-group-over-qp-case-1-and-the-11-census)
5. **Scope of the translate search.** The opening assertions about “the only identities” and the closing “exactly” have no proof of completeness for arbitrary translates. Keep Proposition 16 and describe which chord/tangent identities produced a curve. [Part 2, §5](../../surfaces/quotients/PART2.md#5-genus-one-translates-task-3)
6. **Kummer census table headings.** The listed nine hits after deduplication are configuration/equation pairs. The two line rows share the equation $X+X'=0$ in progression coordinates. Say eight distinct equations in the common chart or nine configuration/equation pairs. [Part 2, §2](../../surfaces/quotients/PART2.md#2-the-kummer-census-corrected)

## Uncertain concerns

- The branch numbers for larger odd multiples have no bound in the argument. Rank one settles which sections to study and excludes the known board from all rational sections of case 1. The low-genus section question for larger multiples remains open here.
- The wider Gaussian census is bounded. The normalization, sample quartic and obstruction mechanism were checked separately from completeness of every larger finite run.

## Optional suggestions

- Distinguish the two plane base crossings, the eight points on the normal quotient and the divisorial branch locus on the normalized K3 model in statements citing Proposition 11.
- Record the affine product identity in Proposition 16 directly. It avoids ambiguity about which twist convention is used for the chord slope and makes the local obstruction reproducible.

## Reproduction and statements for Lean

Run the following from the repository root. There are no seeds. The checks use integer or rational arithmetic, SymPy, python-flint and PARI as indicated in the scripts.

| Command | Result | Measured wall time |
| --- | --- | ---: |
| `.venv/bin/python reviews/quotients-part2/check.py` | Normal form, five quotient models and elliptic fibres, rank-one specialization, independence, section branch counts and quartics | 4.4 s |
| `.venv/bin/python reviews/quotients-part2/check_census.py 2` | All 224 graphs at bound two | 0.01 s for the census |
| `.venv/bin/python reviews/quotients-part2/check_census.py 12` | All 175,728 graphs at bound twelve | 5.8 s |
| `.venv/bin/python reviews/quotients-part2/check_rational_slopes.py` | All 456 rational-slope cases in Corollary 15 | 0.3 s |

The normal-form identities and board substitution, the two character parities and crossing table, the square-class calculation at $11$, the three small branch counts and the affine quartic product identity are suitable for Lean. Treat specialization injectivity, the exact certified rank, and the Shioda height formula as named inputs if formalizing the generator argument.

## Next

1. Use the generator to study the intersections of the higher odd-multiple sections with the second branch divisor. A uniform odd-intersection bound would address the remaining question for case 1.
2. Carry the exact arithmetic and normalized branch test to the pencils in cases 2 and 5, where the geometric rank bound is four.
