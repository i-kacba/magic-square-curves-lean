# Referee report on constant classes and the local filter

The local filter is valid for projective lifting. The translate argument requires a distinction between the fixed-class cover and the seven-square surface. The two are related by a quotient that can lower genus. The asserted completeness for relation curves on the seven-square surface is false, and two entries in the table have rational lifts with varying class. [Report under review](../../seven/marks/PART2.md)

| Claim | Verdict | Status of the citable result below |
|---|---|---|
| Theorem L and Corollary L1 | Confirmed with caveats on projective scaling, distinctness and the real place. | written proof, independently refereed |
| Local census | Confirmed for 103 rational line and conic records. The additional rational quartic in the file also fails at 2. | computer algebra / numerics only |
| Proposition 1.3 and Lemma 1.5 | Confirmed for parallel rows. For intersecting triples the generic degree bound is four. The Gauss bound holds with the stated exclusion of components of the branch divisor. | written proof, independently refereed |
| Theorem 1.4 | Error in the varying-class completeness claim and in the constant-class tags for two `7d` images. The 17-image table applies to genus-at-most-one curves on the fixed-class cover. The two curves labelled new were already known in the project. | computer algebra / numerics only |
| Corollary 1.6 | Confirmed for admissible projective boards, using the fixed-class cover. | written proof, independently refereed |
| Proposition 1.2 | Confirmed for rational lifts and when the genus-one mark is nonconstant. Error in the general isogeny claim: a constant half-mark can have a non-CM genus-one lift. | written proof, independently refereed |
| Proposition L3 | Confirmed for splitting over the local field and for the implication from a smooth point in the ball. Gap in the claimed converse on point existence. | written proof, independently refereed |
| Part 1 corrections | The normalization, subgroup order, scope and Caro–Garcia-Fritz corrections address the original defects. Corollary 4.5 follows by applying the repaired theorem to the components dominating the base, as detailed below. | written proof, independently refereed |

## Statements that can be cited

### The image at 2 and 3

**Status: written proof, independently refereed.** Write $q_2=8$ and $q_3=3$. For $p\in\{2,3\}$ and any seven- or eight-cell set $A$, a point of $\mathbf P^2(\mathbf Q_p)$ lifts projectively to $X_A(\mathbf Q_p)$ exactly when it lies in

$$
U_p=\{(1:s:d):s,d\in q_p\mathbf Z_p\}.
$$

The same condition describes the image of $X_9(\mathbf Q_p)$. Every cell is a nonzero unit square in the representative with $m=1$. The equivalence even allows zero kept roots on the input side. If distinctness is part of admissibility, remove the eight coincidence lines from the ball. In particular its centre is all equal.

For necessity, choose a representative already scaled so that the kept entries are actual squares. At least one complete row and one complete column are present. Their entries recover $m,S,D$ by integral linear combinations. The minimum valuation of the tuple is therefore the minimum valuation of the kept entries and is even. Divide out that common power of $p$ to obtain a primitive representative that still has square entries. Modulo 8 a three-term progression of square residues has step 0 or 4 and its terms are congruent modulo 4. Modulo 3 the step is zero. Apply this to a row and a column. Their shared entry must be a unit, since otherwise both steps and $m$ would be nonunits. At 2 all three odd squares in each progression are now 1 modulo 8, giving steps 0 modulo 8. The assertion at 3 follows from unit squares being 1 modulo 3. Sufficiency follows directly by taking $m=1$ and using the unit-square criteria. Arbitrary plane representatives may have even $m$ or $3\mid m$ and non-square entries after scaling. The criterion uses $S/m,D/m$, so it is invariant under that scaling. A primitive integral tuple of actual squares has $m\equiv1\pmod{24}$ and $S,D\equiv0\pmod{24}$. The finite check tests all 36 labelled seven-cell sets and all nine labelled eight-cell sets at each modulus.

For a homogeneous primitive integral equation $F=0$, a necessary condition for a rational board is the existence of solutions to $F(1,8s,8d)=0$ in $\mathbf Z_2^2$ and $F(1,3s,3d)=0$ in $\mathbf Z_3^2$. In particular $24\mid F(1,0,0)$. Either test can use a singular point. The coefficient check is a necessary congruence, and even the full ball tests only give local information. A constant ratio of two cell functions on a curve carrying a board has signed square-free part 1 modulo 24, whether the cells are kept or released. If both are kept the ratio is positive. Bremner–Sallows has $(m,S,D)\equiv(1,0,0)\pmod{24}$. [Independent finite check](check_local.py)

**Status: computer algebra / numerics only.** The 103 records with rational line or conic image and $k\ge7$ give the following exact counts. They count configuration and plane-image records, and include the nine-cell line record. I verified the supplied parametrizations as full linear or Veronese parametrizations. For each affine parameter chart a univariate Bézout identity with integral coefficients bounds the maximum common valuation of its three coordinates. This gives a finite exact test in the two charts over each local field.

| Image and degeneracy | Fail at 2 and 3 | Fail at 2 only | Pass both |
|---|---:|---:|---:|
| Nondegenerate line | 26 | 10 | 0 |
| Degenerate line | 4 | 0 | 25 |
| Nondegenerate conic | 38 | 0 | 0 |

All 25 passes are line records through $(1:0:0)$ with equation $D=0$ or $S=D$ in their recorded frames. The 74 nondegenerate line and conic records fail at 2. The additional rational-base record $\Phi$ has $F(1,0,0)=1$ and fails both tests. Its absence from the 103-record computation is a restriction on the denominator of the count. [Census data](../../search/low-degree/census.json) · [Independent test](check_local.py)

### Constant classes, elliptic translates and the finite bound

**Status: written proof, independently refereed.** Work in characteristic zero and on the open chart of distinct nonzero entries. The half-mark becomes a morphism from the normalization to $E_c$ when the class of its step is the constant class $c$. If two distinct complete lines have constant class, the two distinct pencils of abscissae determine the plane point generically. The joint morphism is nonconstant. If the normalization has genus at most one, it has genus one, and its image in the product of the two elliptic curves is a translate of an elliptic subgroup. After untwisting over the algebraic closure, the subgroup is parametrized by coprime $\alpha,\beta\in\mathbf Z[i]$. The normalized covering of this translate is unramified by Riemann–Hurwitz. The adjunction of each remaining square root therefore has even valuation at every place, using the row's scale for parallel rows and the common root as scale for intersecting lines. The two half-marks recover the root ratios within both progressions. A parallel pair leaves one root to adjoin. An intersecting pair covers five cells and leaves two roots to adjoin, giving degree at most four.

In the parallel case write $T'$ for the translate in half-mark coordinates and $T=[2]T'$ for its image in mark coordinates. The map $T'\to T$ has degree four and is étale. On $T$ put $h=c_1x(A)+c_2x(B)+c_3$. On the nondegenerate chart a component on the fixed-class cover $W_c$ above $T'$ has genus one exactly when $h$ has even divisor on $T$. A connected double cover has genus $1+2r$ if $r$ counts geometric odd places on $T$, or $1+r'/2$ when the count $r'$ is on $T'$.

The closure $Z$ of $h=0$ is a $(2,2)$ numerical divisor on the product. It has arithmetic genus five, with one ordinary node at each pair of simultaneous ramification points of the degree-two abscissa maps that maps into the $(1,1)$ graph. In particular $(O,O)$ counts as a node. The four node counts in the report are correct. Away from the excluded coordinate-infinity fibres, parity on $T$ is exactly local intersection parity with $Z$, since the pole divisor correction $2F_1+2F_2$ is even. This also handles a cancellation at $(O,O)$.

Let $N$ be the node count and assume $T\not\subset Z$. The invariant form $\beta\,dz_1-\alpha\,dz_2$ pulls back to the component normalizations of $Z$. A nonparallel branch of contact order $i$ uses $i-1$ zeros of the form. Parallel components are disjoint from $T$. The form has at most $8-2N$ zeros in total, by the nodal genus formula and the absence of rational curves in the abelian surface. At a smooth intersection the even order is bounded by twice its contribution to the zero count. At a node there are two branches and the order is twice the baseline order one, plus their zero contributions. Consequently

$$
2(|\alpha|^2+|\beta|^2)=T\cdot Z\ \le\ 2(8-2N)+2N,
\qquad |\alpha|^2+|\beta|^2\le 8-N.
$$

Every eligible translate passes through a node or is tangent at a smooth point. A direction parallel to a component of split $Z$ on `7a` meets the other component transversely away from nodes, so the node candidates suffice in that direction. This gives a finite candidate list.

### Corrected scope of the catalogue

**Status: computer algebra / numerics only.** The equations in §1.4 describe the plane images of the nondegenerate curves of genus at most one on the geometric fixed-class cover. The fixed-class cover is obtained on the root-coordinate chart by adjoining the square root of the common step divided by one kept cell. Its quotient by the square-root involution is $X_A$. A component $C$ on $X_A$ has constant geometric step class precisely when this degree-two extension splits over $\overline{\mathbf Q}(C)$. The list on $X_A$ with **constant** geometric step class and genus at most one is the table with the `7d` line $2m+S=0$ and the `7d` quartic removed. Both of these omitted images have rational lifts on $X_A$. Neither can have constant two-row class, by the two-mark reduction. The quintic on `7d` is a distinct case and remains in the constant-class list.

The independent enumeration represents translates as graphs with one coordinate of multiplier one, allowing either coordinate. This suffices here because $N\ge2$. A primitive Gaussian pair of norm sum at most six has a unit entry, since two nonunits with this bound would both be divisible by $1+i$. The coordinate direction with the fixed point at infinity is degenerate. For a finite fixed point its abscissa is forced by the condition that the zero of the moving abscissa's linear expression lie over 2-torsion. In the nonaxial directions I enumerate tangent and node seeds over the exact algebraic numbers and identify them by the graph offset. An odd valuation of the norm of the seventh-cell function certifies an odd place upstairs. Where the norm gives no certificate, the divisor is computed in characteristic zero over the offset's number field. For each surviving image I test the equation by exact substitution in this field. The conics are graphs of fractional linear maps. The `7d` quartic and quintic are linear in one variable with coprime coefficients in their respective progression charts, and $\Phi$ is irreducible by the discriminant below. [Independent graph computation](check_translates.py)

| Configuration | Directions | Distinct affine candidates | Even translates | Nondegenerate plane images on the fixed-class cover |
|---|---:|---:|---:|---:|
| `7a` | 14 | 44 | 10 | 1 |
| `7b` | 22 | 94 | 12 | 3 |
| `7d` | 38 | 190 | 18 | 7 |
| `7g` | 38 | 188 | 20 | 6 |

This independently reproduces all 17 equations, including both `7d` images with rational lifts on $X_A$. The original 16 even seed records for `7b` include duplicates. Counts also differ where the original program runs directions beyond the Gauss bound.

The remaining axial images have constant class because one abscissa is constant. In the progression charts the three conics are $uv=-1$ on `7a`, $uv=1$ on `7g` and $uv+v-u+1=0$ on `7b`. On the first two, products of a cell in each row give $u$ times a constant times a square, for instance $(u+1)(v-1)=-(u+1)^2/u$ for $uv=-1$. On `7b`, $(u+1)(v+1)=2u$. Since products of normalized kept cell entries are squares on the root cover, these identities verify constant geometric step class. For these other images an elliptic lift on the fixed-class cover maps to a genus-one lift on $X_A$: the fixed-class cover splits along the image component.

The `7d` quintic is the earlier quotients quintic. Set $X=m/D$, $X'=(m+S)/D=t$. Its equation is

$$
X(t^2+1)^2=4t(t^2-1).
$$

Here $X+1=(t^2+2t-1)^2/(t^2+1)^2$, $X-1=-(t^2-2t-1)^2/(t^2+1)^2$ and $2X-t=-t(t^2-3)^2/(t^2+1)^2$. Relative square classes have rank three with odd support $0,1,-1,\infty$. Thus the preimage has eight genus-one components defined exactly over $\mathbf Q(i)$. The constant relation group is generated by $-1$: after discarding squares, the absolute factors lie in the span of $-1,t,t-1,t+1$ and the first two displayed identities force the class $-1$. The step divided by the row cell $X+1$ is a square on the base itself.

The `7g` quartic is exactly $\Phi$ of Theorem Q after $S\mapsto -S$. It is also Proposition 16 of the quotients report in that reflected frame. With $x=(m+D)/S$ and $z=(m-D)/S$ in the quotients frame, its equation is quadratic in $z$ with discriminant $-96(x^3-x)$. Its normalization has function field $\mathbf Q(x,w)$ with $w^2=-(x^3-x)/6$. Over the algebraic closure, the plane normalization comes from the translate $(P,P+R)$ with $x(R)=-2$, and the seventh cell is a square up to a constant by the chord identity. The product of the three cells in the first progression, divided by the cube of the step, equals $x^3-x=-6w^2$. Thus the step class on the lift is constant, represented by $-6$ in this chart, and the lift is unramified. The genus-one components have exact field $\mathbf Q(\sqrt2,\sqrt3)$, 16 components, with basis of relation classes $2,3,6,2$ as verified in the earlier review. The script below also checks the class-2 identity of the quotient description. Neither the quartic nor the quintic is new here. [Independent identities](check_curves.py) · [Quotients result](../../surfaces/quotients/PART2.md) · [Refereed Theorem Q](../low-degree/REPORT.md)

### Finiteness and one constant class

**Status: written proof, independently refereed.** For each of the four configurations and each prescribed two-row step class $c\in\mathbf Q^*/\mathbf Q^{*2}$, a fixed plane curve over $\mathbf Q$ carries finitely many admissible projective rational boards of class $c$. Indeed the boards of class $c$ lift to rational points of $W_c$. An infinite set would lie infinitely often on a geometrically integral component above the plane curve and give genus at most one by Faltings and normalization. Such a component lies over an even translate. Every admissible image in the corrected fixed-class-cover catalogue fails the 2-adic coefficient test. A degenerate image has no admissible boards. This proof includes the two images on which the quotient drops genus, since it uses genus on $W_c$ throughout.

A rational lift with one constant class has a constant half-mark, hence plane image a line through the corresponding progression's triple point. Conversely on such a line the ratios of the three progression cells to the step are constant. If the half-mark of a genus-one lift is nonconstant, the normalization is geometrically isogenous to $E$, and over $\mathbf Q$ with a rational point it is isogenous to $E_c$ with equal rank and $j\in\{1728,66^3\}$. This follows from the isogeny and the rational CM $j$ values of orders in $\mathbf Q(i)$. A constant half-mark gives a line image. Its genus-one lifts need not be CM. For a genus-one component over a line with four crossing places, the sign deck group has order eight. Its quotient by the translations is order two, because the group has exponent two and has nontrivial inertia. The translation subgroup is the full 2-torsion, since it is of order four and exponent two. Its quotient curve is the elliptic double cover branched at all four places and has the same $j$ as the lift. The cross-ratio check uses this fact. The rational-point and rank clause gives no further cases on nondegenerate low-genus lines: the nonsquare ratio of the line theorem already excludes a component defined over $\mathbf Q$. [Line check](check_curves.py) · [Refereed line theorem](../surfaces-invariants/REPORT.md)

### What the 2-adic obstruction statement proves

**Status: written proof, independently refereed.** Let $B$ be geometrically integral over $\mathbf Q$ and take a geometric lift component on a seven-square resolution to which Theorem F applies. In particular the component must be negative to use that theorem. The square classes defining its field lie in $\langle-1,2,3\rangle$. Restriction to $\mathbf Q_2^*/\mathbf Q_2^{*2}$ is injective on this group. Thus such a component descends to $\mathbf Q$ exactly when it descends to $\mathbf Q_2$. At a smooth $\mathbf Q_2$-point of $B$ in $U_2$, every point of the étale fibre is rational and lies on just one geometric component. Each such component is fixed, so the obstruction is trivial for the components in the range of Theorem F. Conversely a $\mathbf Q_2$-point of a component projecting to the smooth open of $B$ off the kept lines lies in the ball, by Theorem L. The arithmetic splitting implication does not supply a local point. Avoid using the conjectural equivalence between trivial obstruction and existence of a smooth point in the ball as a search restriction. [Refereed Theorem F](../ns-field/REPORT.md)

### First-report corrections

The repaired Theorem 4.4 correctly uses a $\mathbf Q$-defined translate and independence of the two half-marks to force $c=154$, before using étaleness at the known board to get a rational point on the normalization. The subgroup used at 37 has order 18 and exponent 6, and the full image has order 36. The scope sentence correctly restricts the result to constant function-field class. The Caro–Garcia-Fritz remark now distinguishes the fixed-axis theorem from its use on a curve of boards, which requires a twist lift of appropriate genus. Applying the same normalization argument to each component above a plane curve through Bremner–Sallows proves Corollary 4.5 independently of the generalized census. In detail, infinitely many boards of a prescribed class would produce a $\mathbf Q$-defined genus-at-most-one component on $W_c$ dominating the plane curve. Its closure contains a point over the known plane board. Every choice of root signs in the fibre of $X_A$ there is rational and the sign group preserves D-class. The image component on $X_A$ would then have constant D-class and violate 4.4. Introduce $G_1,G_2$ in $E_c$ after untwisting or identifying $c=154$. The isogeny step uses $\psi(E'(\mathbf Q))\supseteq 2E_c(\mathbf Q)$, including degree one. The seventh-cell function in the sieve is $2x(A)-x(B)-154$ in the scaled coordinates, as in the script. Sign changes in the marked base points are accompanied by changes in the direction signs. [Corrected first report](../../seven/marks/REPORT.md) · [First review](../seven-marks/REPORT.md)

## Defects

1. **Theorem 1.4 includes varying-class curves it does not enumerate.** On `7b`, take $X=t$, $X'=-t$. This is the plane line $2m+S=0$ coming from the subgroup $(P,[i]P)$ through $(O,O)$. It is nondegenerate. Its six row cells are $t+j,-t+j$ and the seventh is $3t-1$. The relative branch places are $0,1,-1,1/3$, of rank three. The geometric lifts on $X_A$ have genus one, and this line is missing from Theorem 1.4. The conjugate conics $2XX'\pm i(X'^2-1)=0$ are also absent. On one of them $X'=t$, $X=i(t^2-1)/(2t)$ and the relative branch places are $0,1,-1,i/(i-1)$. The rank is three. The conjugate has the conjugate branch set. These are Gaussian direction images, with geometric genus one on $X_A$. The seventh-cell function has odd order on the associated mark translates, explaining why the fixed-class-cover test excludes them. [Independent branch counts](check_curves.py) · [Earlier Gaussian census](../../surfaces/quotients/PART2.md)
2. **The deck and constant-class tags are incorrect.** $T=p+H$ is stable under negation exactly when $2p\in H$. Passing through the origin is $p\in H$. The criterion on a half-translate uses its own offset, and the involution can also exchange the two components of a split double cover. The script's tag examines which seed was used to generate a translate. It is not a test of negation or of the step class. On `7d`, normalize the line $2m+S=0$ by $X=t,X'=-t$ and the quartic by $X=t,X'=-(t^2+1)^2/(4t(t^2-1))$. Each base has relative rank two and three branch places, hence all geometric lifts are rational and their two-row class varies. Both belong in a catalogue of images from $W_c$, with the genus and class on $X_A$ stated separately.
3. **Proposition 1.2(b) has non-CM counterexamples.** On `7a` the nondegenerate line $3m-S-D=0$ has constant diagonal class $(S+D)/m=3$. In the chart $D=1$ the four branch points are $m=-1,0,1/2,1$, giving cross-ratio $3/2$ and $j=21952/9$. A CM $j$ is an algebraic integer, so these geometric genus-one lifts are not isogenous to $E$. The broader line check gives $1728$, $438976/225$, $21952/9$, $35152/9$ and $148176/25$ for constant-mark genus-one lines across the seven-cell configurations.
4. **The local smoothness and real-place sentences overreach.** The arithmetic filter may use singular points. For a concrete example let $q=-41496/180625$, $r=138600/180625$, $U=S-qm$, $V=D-rm$. The geometrically integral cubic $m(U^2-2V^2)-V^3=0$ carries the known board. Its only point in $U_2$ is that board and it is singular there: after $m=1$, $V$ belongs to $8\mathbf Z_2$, and $U^2=V^2(2+V)$ has odd right-hand valuation whenever $V\ne0$. At the real place $(8:6:5)$ is a projective real board for `7b`, with all entries distinct and all kept cells positive, but the released entry $m-S-D=-3$ prevents a nine-square real lift. The claim at $\infty$ requires positivity of all nine entries.
5. **L3 promotes descent to point existence.** State the two implications with their actual hypotheses. For screening an arbitrary integral plane curve use Theorem L and L1. The rational-parametrization checker tests points on the parametrization, which may omit a singular plane point that has no rational point above it on the normalization. This limitation has no effect on the rational line and conic counts.

## Uncertain concerns and optional suggestions

- The final version should reserve “constant-time” for the coefficient congruence once the coefficient is available. The full local test is a solubility computation. The subject script raises at its fixed depth limit and should describe that behavior, especially when used on arbitrary parametrizations with base points.
- The subject's modular odd-divisor rejection is valid on a smooth proper elliptic model of good reduction when the rational expression specializes as a nonzero rational function. One can remove the vertical uniformizer order and restrict the horizontal divisor to the special fibre. An even horizontal divisor still restricts to an even divisor. For replay, log the residue prime, the reduction map and one reduced odd place, or use the characteristic-zero check here.
- I found no argument from trivial $\kappa$ alone to local solubility under the negative-curve hypothesis. The singular cubic in the defects section concerns the general-purpose filter and does not purport to decide that converse in the negative low-genus range.

## Reproduction

Run from the repository root with the project's Python environment and Sage's Python.

```sh
.venv/bin/python -B reviews/seven-marks-part2/check_local.py
.venv/bin/python -B reviews/seven-marks-part2/check_curves.py
sage-python -B reviews/seven-marks-part2/check_translates.py 7a
sage-python -B reviews/seven-marks-part2/check_translates.py 7b
sage-python -B reviews/seven-marks-part2/check_translates.py 7d
sage-python -B reviews/seven-marks-part2/check_translates.py 7g
```

The four graph runs together completed within 450 seconds. They use exact algebraic numbers for root isolation and exact number fields for divisors. Approximate coordinates in printed diagnostics are Sage's display of algebraic numbers. They do not enter the tests.

## Statements for Lean

The primitive residue checks at 8 and 3 and the eight local square-class representatives are finite. The Gauss bound can be split into a formal numerical inequality and named algebraic geometry hypotheses on intersection multiplicity and the canonical divisor of a component normalization. The polynomial identities and finite branch ranks for the two omitted `7b` cases and the `7d` quintic are exact elementary targets.

## Next

1. Replace the summary of Theorem 1.4 with the fixed-class-cover classification and update the constant-class tags. Keep Corollary 1.6 in the admissible chart.
2. Use the exact projective balls and coefficient congruence in the search instructions. State component descent and smooth local solubility as distinct tests.
3. The classification of low-genus varying-class curves on $X_A$ remains a separate problem. Include the missing rational-plane line and the two conjugate conics in comparisons of the classification methods.
