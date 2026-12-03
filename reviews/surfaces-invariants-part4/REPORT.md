# Referee report on invariants, part 4

The seven-square negative-curve bounds are **331 and 335**. For eight squares the canonical degree is even, giving **954 and 958**. The translate argument gives a stronger bound of **37 or 42** for a curve disjoint from all seven distinct translates in a free Campedelli group.

| Claim | Verdict | Scope |
| --- | --- | --- |
| 1. Optimized Miyaoka inequality | **Confirmed with stated caveats** | The interior minimum and the seven-square thresholds reproduce. Use Miyaoka's separate smooth-rational bound at the endpoint. The eight-square values in Part 4 are valid upper bounds and can be decreased by one. |
| 2. Extra branches, Hodge, translates | **Confirmed with stated caveats** | The two Lu–Miyaoka inequalities and the Hodge upper bound hold. Translate intersections are counted with multiplicity. Seven distinct translates require trivial stabilizer. The stated disjointness thresholds come from a relaxation. |
| 3. No global bound from the named constructions | **Confirmed with stated caveats** | The Chern and ramification comparisons hold in the named constructions. The region in §1.3 describes necessary inequalities. It contains two overstatements about translates and moving curves. |
| 4. Hourglass symmetric differentials | **Confirmed with stated caveats** | The scalar extension conditions hold. Independent exact modular calculations reproduce degrees 1–6. The code and stored quarter-point rank data were inspected for degrees 7–15. A fresh rank computation in those degrees was **not checked**. |
| 5. Catalogue of 130 records | **Confirmed with stated caveats** | Twelve records across all eight configurations reproduce, including the two higher-degree rational families and all four square-zero families. Node incidence is unfilled for 25 cell-line rows. The field column gives the field of the plane image. Completeness outside the stated source lists was **not checked**. |

[Reviewed report](../../surfaces/invariants/PART4.md) · [Catalogue](../../surfaces/invariants/curve_catalogue.json)

## Statements safe to cite

### 1. The optimized inequality

**Status `written proof, independently refereed`.** Work on the smooth minimal resolution over the complex numbers. Let \(Y\) be an integral curve of geometric genus \(g\in\{0,1\}\), \(k=K\cdot Y\), \(s=Y^2\), \(h=g-1\), and \(c=3c_2-K^2\). Miyaoka's Theorem 1.3(i) applies on a smooth projective surface of nonnegative Kodaira dimension. The genus is that of the normalization and the curve may be singular. A point of the canonical model resolved by an exceptional curve has no extra term in this application. The self-intersection and genus defect are those of the strict transform. The theorem also applies to an exceptional curve considered on its own. The assumption \(K^2>c_2\) in the global degree theorem does not enter (i). [Miyaoka 2008, Theorem 1.3 and conventions](https://www.kurims.kyoto-u.ac.jp/~prims/pdf/44-2/44-2-15.pdf) · [Nine-square use and proof scope](../genus-one-degree-bound/REPORT.md)

Set \(A=s+3k-6h\) and \(B=k-3h\ge0\). For \(0\le\alpha\le1\), the necessary inequality is
\[
F(\alpha)=\frac A2\alpha^2-2B\alpha+c\ge0.
\]
If \(A>0\) and \(A\ge 2B\), the minimizer is \(2B/A\), giving
\[
s\ge L_c(k,h):=\frac{2(k-3h)^2}{c}-3k+6h.
\]
If \(A<2B\) and \(B>0\), the minimum is at \(1\). The case \(A=B=0\) gives a constant polynomial. Adjunction \(s=2h+2\delta-k\) shows that the interior range includes every curve of the given genera except smooth rational curves. Those have \(s=-k-2\). The endpoint gives \(k\le c-4\), and Miyaoka's Remark A gives \(k\le c-5\) on these minimal surfaces. The same displayed lower bound follows for those curves from Remark A: the convex quadratic \(L_c(k,-1)+k+2\) is nonpositive at both ends of \([0,c-5]\) for \(c=224,640\), and also for the Campedelli value \(c=28\). Thus the bound holds for all the curves in scope with the additional citation. In particular for seven cells it is
\[
s\ge\frac{(k-3h)^2}{112}-3k+6h,\qquad
\delta\ge\frac{(k-3h)^2}{224}-k+2h.
\]
The difference from the \(\alpha=1\) lower bound on \(s\) is \(2(k-3h-c)^2/c\). Equality of the two bounds occurs at \(k=c+3h\), hence at 221 in genus zero and 224 in genus one for seven cells. [Miyaoka 2008, Remark A](https://www.kurims.kyoto-u.ac.jp/~prims/pdf/44-2/44-2-15.pdf) · [Exact endpoints](check_bounds.py)

On the seven-cell resolutions the largest numerical degrees permitting \(s<0\) are 331 in genus zero and 335 in genus one. Strict positivity of \(s\) follows for \(k\ge332\) and \(k\ge337\), respectively. At \((g,k)=(1,336)\) the lower bound is zero. On eight cells, \(c=640\) and \(K=2\sigma^*H\), so \(k\) is even and adjunction makes \(s\) even. The greatest negative square to test is \(-2\). The final even degrees permitted numerically are 954 and 958. The published 955 and 959 are the endpoints of the integer scan without the even-degree restriction. The threshold check evaluates the boundary values and verifies that the quadratic lower bound is increasing on the excluded tails. The negative-curve lattice range is \(2g-2-k\le s\le-1\) with adjunction parity and the sharper lower bound wherever stronger. These inequalities concern possible classes, with geometric realization a separate question. [Canonical class and Chern numbers](../surfaces-invariants/REPORT.md#singularities-invariants-and-canonical-map) · [Earlier negative-curve range](../ns-field/REPORT.md) · [Exact endpoints](check_bounds.py)

### 2. Intrinsic singularities and translate intersections

**Status `written proof, independently refereed`.** Lu–Miyaoka's Theorem 1 requires some multiple of \(K+Y\) to be effective. Here \(p_g=7\) gives an effective canonical representative. Normalization identifies finitely many sets of \(r_p\) points, one set for each singular point, so \(\chi_{\mathrm{top}}(Y)=2-2g-\sum_p(r_p-1)\). Parts (2) and (4) consequently give, separately,
\[
\sum_p(r_p-1)\ge k-220-4g,\qquad
n_{\mathrm{ord}}(Y)\ge k-220-4g,
\]
where \(n_{\mathrm{ord}}\) counts ordinary double and ordinary triple points of the curve on the resolution. A unibranch point contributes zero to the first left side. Meeting a surface exceptional curve transversely at a smooth point is neither type of singularity in these counts. [Lu–Miyaoka 1995, pp. 664–665](https://doi.org/10.4310/MRL.1995.v2.n6.a1)

For the \(K\)-orthogonal, disjoint \((-2)\)-curves \(E_x\), the class
\[
Y-\frac{k}{16}K+\frac12\sum_x(Y\cdot E_x)E_x
\]
is perpendicular to \(K\) and all the \(E_x\). Its square is nonpositive, proving \(s\le k^2/16-\tfrac12\sum_x(Y\cdot E_x)^2\). Combining with the lower bound gives \(\sum_x(Y\cdot E_x)^2\le(3/28)k^2+6k+O(1)\) for \(g\le1\). [Nodal resolution and canonical class](../surfaces-invariants/REPORT.md)

Let \(p:X\to S=X/H\) be an étale Campedelli quotient of the resolution, and first suppose \(H\cap\operatorname{Stab}(Y)=1\). The image \(C\) has the same normalization as \(Y\). Projection formula and \(p^*C=\sum_{a\in H}aY\) give \(K_S C=k\) and \(C^2=s+T\), where \(T=\sum_{a\ne1}Y\cdot aY\). The sum includes local intersection multiplicities. On \(S\), \((K_S^2,c_2)=(2,10)\), so Miyaoka gives \(C^2\ge L_{28}(k,h)\). Hence \(T\ge L_{28}(k,h)-s\ge k^2/112-3k+O(1)\). The relaxed comparison with \(s\le k^2/16\) and parity reproduces 289 and 336 for \(T=0\). In genus zero 290 is rejected by the integer parity ceiling even though the continuous ceiling admits it. [Étale Campedelli quotients](../campedelli/REPORT.md) · [Exact thresholds](check_bounds.py)

**Status `written proof, unrefereed` for the following strengthening from this review.** Hodge index applied to \(Y-aY\), which is orthogonal to \(K\), gives \(Y\cdot aY\ge s\) for each \(a\). For trivial stabilizer this yields \(T\ge7s\), and hence
\[
T\ge\frac78 C^2\ge\frac{(k-3h)^2}{16}-\frac{21}{8}k+\frac{21}{4}h.
\]
If all seven distinct translates are disjoint from \(Y\), then \(C^2=s\le0\). The quotient inequality gives **\(k\le37\) in genus zero and \(k\le42\) in genus one**, including the possible smooth-rational endpoint via Remark A. These are necessary upper bounds. For nontrivial stabilizer of order \(t\), the induced étale cover of normalizations has degree \(t\), so \(h(C)=h/t\) and \(K_SC=k/t\). Summing over the other *distinct* translates gives \(t C^2=s+T_{\mathrm{dist}}\). The corresponding conclusions are \(T_{\mathrm{dist}}\ge(1-t/8)\,t L_{28}(k/t,h/t)\) and, for genus one and disjoint distinct translates, \(k\le42t\). In genus zero freeness gives \(t=1\). In genus one the stabilizer acts by translations on the normalization, so \(t\le4\). The sample square-zero conic lift on `7h` has a nontrivial stabilizer for an admissible Fano labelling, so the distinction occurs in the catalogue. [Exact thresholds](check_bounds.py) · [Checked stabilizer example](check_catalogue.py)

### 3. Scope of the unbounded region

**Status `written proof, independently refereed` for these limited comparisons.** A double cover smoothing \(\ell\) branched nodes has \(K_Z^2=32\) and \(c_2(Z)=160-3\ell\). A union of complete fibres can contain 16 or 32 nodes when the chosen configuration admits it. More generally the orbifold Euler number of the canonical nodal surface is \(80-3n/2\ge20\) for \(n\le40\). An étale-in-codimension-one cover of that model scales the ratio of this Euler number to \(K^2=16\). Its resolution can only increase the Euler number relative to the covered orbifold value, while the possible nodes are crepant. Hence no such cover supplies \(K^2>c_2\). The Campedelli quotient instead divides both smooth invariants by eight and retains the ratio five. Numerically the quotient bounds still admit unbounded multiples of \(K\), with \(s=k^2/16\) and \(T=7s\) in the trivial-stabilizer comparison. [Nodal covers](../../surfaces/invariants/REPORT.md#8-which-finiteness-theorems-apply) · [Campedelli quotient](../campedelli/REPORT.md)

On the hourglass the refined Riemann–Hurwitz bound is \(K_XY\le4g-4+N_1\), where \(N_1\) counts normalization places over either kind of exceptional curve. The product computation in Part 4 uses the total reduced pullback of a nonbranch plane curve, away from the exceptional cases giving components of the contracted fibres themselves. For the image orbit on the singular product quotient \(K_{X'}D=64d\). On the smooth product the pullback is numerically \(2dK\), with \(K^2=512\), \(K D_{\mathrm{prod}}=1024d\). If the quotient orbit has \(n\le64\) components and normalized ramification deficit sum \(R=\sum(1-1/e)\) across their places, then the sum of \(g(B)-1\) upstairs is \(16n(g-1)+8R\). The inequality from the two projections to genus-nine factors gives \(64d\le4n(g-1)+2R\). Thus \(R\ge32d-2n(g-1)\). In the large-degree optimization on the product, take a limiting slope \(r=\lim R/d\). The leading terms give \(A/d^2\to2048\), \(B/d\to1024-24r\), \(c=256\). When \(B\) has a positive leading term the optimizing \(\alpha\) is of order \(1/d\), and the test would exclude a slope \(r<64/3\). The ramification lower bound is already \(r\ge32\). This specific route therefore supplies no uniform cutoff. The inequalities retain finite incidence as a separate possible bound. [Hourglass degree and incidence argument](../surfaces-invariants-part3/REPORT.md#1-the-hourglass) · [Product construction](../hourglass-product/REPORT.md)

In §1.3 the numerical conditions are necessary for any hypothetical family, with the stabilizer correction above. For each fixed \(k\) only finitely many curves of genus at most one occur on the resolution. Their images in the canonical model belong to bounded Hilbert families, and a positive-dimensional family of such curves sweeping out a general-type surface would give a generically finite surface cover fibred with general fibre of genus at most one, a contradiction. This proves equivalence between finiteness and a uniform bound on \(k\). Passing to a subsequence with distinct classes and strictly increasing \(k\) is legitimate. A curve whose class is defined over \(K_A\) and has a unique effective representative descends to \(K_A\). Otherwise it may belong to a positive-dimensional linear system of any dimension. A pencil containing the curve can be chosen, with no assertion that the complete system is a pencil or that its general member has small genus. For a smooth plane image, the assertion about free cells is conditional on Proposition Δ in the cited report. The finite degree of a smooth plane image of genus at most one already bounds its degree by three, and the lift degree is at most 64. Consequently no unbounded family has smooth plane images for infinitely many of its members. [Statements F′, M and Δ](../../exotic/second/PART2.md#12-theorems-f-and-m) · [Bounded-incidence finiteness argument](../surfaces-invariants-part3/REPORT.md#1-the-hourglass)

### 4. Symmetric differentials of the hourglass

**Status `written proof, independently refereed` for the geometric reduction.** After pulling a section to the product off the fixed points, extension of the locally free tensor sheaf across the finite set gives a global invariant tensor on the product. Each bidegree splits into products of inverse character spaces. The four inertia labels consist of three finite cube roots and the fourth point at infinity on the first factor or zero on the second. The labels agree precisely at the 16 scalar quotient points of order four. The 24 unequal pairs have scalar inertia of order two. On a branch, a character eigenvector is a rational function in \(u\) times the indicated radical monomial and a power of \(du\). The pole bounds at the four branch values come by valuation and integer rounding. The second factor is unramified at infinity and needs its separate unramified valuation there. [Product inertia and valuations](../hourglass-product/REPORT.md#statements-safe-to-cite) · [Source linear algebra](../../surfaces/invariants/hourglass_symdiff.py)

For a scalar quotient of order \(r\), put \(q=w_1^r\), \(v=w_2/w_1\) on a resolution chart. At weight \((E_1,E_2)\), a monomial of bidegree \((a,m-a)\) pulls back to terms in \((dq/q)^{m-j}(dv)^j\). Up to a common nonzero factor, their coefficients are
\[
q^{(E_1+E_2)/r}v^{E_2-j}\binom{m-a}{j}.
\]
Requiring the sum of coefficients to vanish for \(j<m-(E_1+E_2)/r\) makes the tensor regular along the exceptional divisor. The chart at the opposite end gives the same condition, since regularity of a rational tensor on the smooth resolution is checked at prime divisors. These binomial conditions are equivalent to the source's power moments in \(a\) when the factorials are invertible. This applies both at nodes and at quarter points. Removing the node exceptionals leaves the quarter-point conditions intact. [Local ray criterion](../surfaces-invariants-part3/REPORT.md#2-contraction-graphs-the-index-two-lemma-and-the-budget) · [Independent resolution-chart code](check_hourglass.py)

**Status `computer algebra / numerics only` for the rank certificates.** Independently generated eigenfunction jets and binomial-coefficient conditions over \(\mathbf F_{193}\) reproduce the invariant dimensions \(0,9,32,104,160,376\) for \(m=1,\ldots,6\). The quarter-point kernels are all zero. The node-only modular nullities are \(0,3,0,5,0,8\). The witnesses mod 193 lift to a characteristic-zero coefficient matrix integral at a place above 193: the roots of unity and the nonzero leading square roots lift by Hensel's lemma, the branch labels remain distinct and the required factorials are units. Rank can drop under reduction, so zero modular kernel proves vanishing in characteristic zero. The same reasoning applies to the source's prime \(1073741953\), whose primality and stored full-column-rank results in degrees 2–15 were checked in the catalogue of ranks. Degrees 7–15 rely on those existing exact computations, with no independent rank replay for them here. The vanishing concerns \(1\le m\le15\). [Independent rank computation](check_hourglass.py) · [Stored rank output](../../surfaces/invariants/hourglass_symdiff.json)

### 5. Catalogue sample

**Status `computer algebra / numerics only` for the exact sample, with the local geometry below.** The twelve zero-indexed rows checked are 0, 3, 8, 55, 74, 90, 94, 95, 97, 104, 125 and 129. They cover all eight configurations. For a line or smooth conic the calculation restricts the equation to each kept cell line, detects tangency by discriminant or gradient, and forms the mod-two inertia group. Above each base point, normalization places correspond to cosets modulo inertia. At a smooth ambient double crossing the paired branches meet with contact one or two according to the other order. At a triple crossing blowing up separates directions, except that a tangent root vanishing to order two can pair two branches with the same direction. Those pairs have transverse contact on the resolution. This gives the genus, arithmetic defect, total incidence and number of distinct exceptional curves without the orbit-square computation in the original catalogue. [Sample and field check](check_catalogue.py)

- `7g` nodal quartics from the rational conic have \((g,k,s,\delta)=(0,4,-6,0)\) on the resolution, with two transverse places on one node exceptional. Their two secants share a triple crossing and the sign of the tangent third cell is outside the component stabilizer, giving separate tangent directions on the blowup. There are 16 components.
- `7d` has 16 rational lifts of \(Z=-R(X)\), with \((0,8,-10,0)\). In the progression chart use \(Q=4X(X^2-1)\), \(P=(X^2+1)^2\), and \((m:S:D)=(XQ:XQ+P:Q)\). The three roots over the first row have square forms \(Q(X+j)\), \(j=-1,0,1\). The other three forms are negative squares and the last is a square. At \(X=0,\pm1\), the orders on the first row are a permutation of \((1,1,2)\), and the fixed nonzero root ratios identify three distinct nodes. The two places at each give distinct tangent directions on the resolution. The affine graph and the infinity chart give smoothness away from the triple point on the plane quartic. The strict transform meets those three exceptionals twice each. The plane quartic is defined over \(\mathbf Q\), while each geometric component has field \(\mathbf Q(i)\). [Previous component-field check](../quotients/REPORT.md) · [Resolution check](../surfaces-invariants-part3/REPORT.md#3-conics-higher-degree-counterexamples-and-the-product-quotient-obstruction)
- The three `7g` quadratic conics and the `7h` rational conic all have eight lifts of \((1,8,0,4)\), disjoint from the node curves. For the three quadratic conics a non-arrangement point on their own base field gives the constant-square classes of all parity relations. Their respective **minimal component fields** over the indicated plane embeddings are \(\mathbf Q(\zeta_{24})\) for the \(\sqrt3\) conic, \(\mathbf Q(\zeta_8)\) for the \(\sqrt{-2}\) conic, and \(\mathbf Q(\zeta_{12})\) for the \(\sqrt{-3}\) conic. All are contained in \(\mathbf Q(\zeta_{24})\). This calculation does not use a negativity-based descent assertion for curves of square zero. [Exact constants](check_catalogue.py) · [Kummer descent](../low-degree/REPORT.md#c1-c2-and-the-boundary-of-the-obstruction)

For a kept cell line, take the distinct zeros of the other six restrictions. At a kept triple point on the line exactly two active cells vanish and their sign sum is the inertia. On the fixed component the sign ratio within their zero class is fixed, so the \(2^{r-1}\) places over that point hit distinct exceptional curves, each transversely. In the two checked cell-line rows the incidence fields are null in the catalogue. The calculation gives eight incidences on eight node curves in row 104 (`7a`), and six on six in row 125 (`7f`). In the centre-line case all the active pairs are opposing forms, giving field \(\mathbf Q(i)\) for the components over the rational line. [Cell-line sample](check_catalogue.py) · [Line lift geometry](../surfaces-invariants/REPORT.md#lifts-of-lines-and-arithmetic)

## Defects

1. In §1.1 qualify the \(\alpha_*\) calculation by its interval of validity and use Remark A for the smooth-rational endpoint. The numerical pair \((g,k,s)=(0,220,-222)\) satisfies (i) for every \(\alpha\in[0,1]\) and fails the displayed optimized lower bound. Remark A excludes it geometrically. The equality point in the comparison with \(\alpha=1\) is \(k=224+3h\). State the even-degree bounds 954 and 958 for eight cells.
2. Restrict assertions about the seven distinct Campedelli translates to trivial stabilizer and refer to intersection multiplicities. In §1.3 use a stabilizer-aware formula or the weaker statement about the formal group sum, with its terms for stabilizing elements explained. Replace the relaxed disjointness bounds by 37 and 42 in the trivial-stabilizer case.
3. The lower quadratic estimate places the normalized class asymptotically at ratio at least \(1/7\) of the Hodge maximum. The lower bound itself is below \(k^2/112\) by a linear term, so it does not put each large-degree class in the stated exact cone. The open-region discussion concerns necessary tests. Also, §1.2 itself gives the `7h` contraction with \(32>28\). The hourglass distinction is that it has the explicit smooth product cover used in the argument. Reserve the assertion about failure of \(K^2>c_2\) for the named nodal covers and the Campedelli quotient.
4. Describe specialization via a residue field at a good prime. A characteristic-zero field cannot embed into a finite field. Positive node-only modular nullities bound the characteristic-zero dimensions from above. Quote zero kernels as equalities and specify positive symmetric degree, since \(S^0\Omega=\mathcal O\).
5. In the catalogue describe `field` as the field of the plane image, and fill or explicitly flag the 25 missing cell-line incidences. Describe the 130 rows as orbit representatives drawn from stated source lists. In particular the 7-cell cell-line lifts have \(2^{5-r}\) components when \(r\) is computed on their six active forms, as opposed to \(2^{6-r}\) off the arrangement.

## Uncertain concerns

- Geometric realization in the large-degree region, the existence of additional low-genus families, and bigness of the hourglass cotangent bundle remain open in these arguments. The numerical comparison of global dimensions and local condition counts assumes information about dependencies that the low-degree results do not give.
- The three `7g` square-zero families were checked as curves on the resolution. Their possible roles as fibres were outside this check.

## Optional suggestions

- Record field of definition of the plane image and minimal field of a geometric component as separate columns. The previously cited \(\mathbf Q(\zeta_{24})\) is still a common field for the three square-zero `7g` families.
- State the translate bounds directly with the stabilizer order when presenting numerical restrictions for lattice work.

## Reproduction

From the repository root, use Python's standard library for the first command and the repository virtual environment with SymPy and python-flint for the others. All computations are deterministic. The scripts take seconds once a compute slot is available.

```sh
python reviews/surfaces-invariants-part4/check_bounds.py
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python reviews/surfaces-invariants-part4/check_catalogue.py
OMP_NUM_THREADS=1 .venv/bin/python reviews/surfaces-invariants-part4/check_hourglass.py
```

The catalogue audit prints the tuple \((g,KY,Y^2,\delta,Y\cdot\sum E_x,\#\{x:Y\cdot E_x>0\},\text{components})\). The hourglass audit prints invariant dimension, node-only modular nullity and quarter-only modular nullity in that order. The higher-degree source results are in the stored JSON linked above.

## Statements for Lean

- The rational quadratic optimization, the endpoint exceptional case, monotonicity on the excluded tails, the parity bound for eight cells and the disjoint-translate thresholds are finite arithmetic once the surface inequalities are named hypotheses.
- The inertia span and point stabilizer calculations for the sample reduce to binary linear algebra. The scalar extension coefficient identity follows from expanding the pullback of a binary tensor on a chart.

## State for resumption

The exact bound check, the twelve-row catalogue sample and the independent hourglass ranks through degree six are complete. No calculation remains in progress. The commands above rerun each completed check.

1. Apply the numerical, stabilizer and scope corrections above to Part 4, its summaries and the lattice-search instructions. Keep 331 and 335 for seven cells and use 954 and 958 for eight.
2. Fill the missing cell-line incidence rows and state the scope of the catalogue's `field` column. The three minimal `7g` component fields are independently available above. The `7d` quintic, the two-cusp plane quartic and curves outside the source lists remain **not checked** here.
3. An independent rank replay for symmetric degrees 7–15 and characteristic-zero dimensions of the positive node-only kernels remain **not checked**. The verified extension method and the independent degrees 1–6 provide the starting checks for a later replay.
4. A geometric description of any surviving unbounded region and the fibration interpretation of the three extra square-zero families remain **not checked**.
