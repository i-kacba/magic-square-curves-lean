# Second review of Carlson's rational-curve classification

**Confirmed.** The proof of Theorem 1.1 works over every algebraically closed field of characteristic zero. All 256 exceptional curves are accounted for. The only other rational curves are the strict transforms of 64 conics over each coordinate axis. I found a correction to the first review concerning the order of a pole. It affects how one uses the differential in subsequent work on genus one.

## Statement safe to cite

**Status — written proof, independently refereed.** Let $V\subset\mathbf P^8_k$ be the surface on which the coordinate squares are the nine values $\ell_{ij}=m+iS+jD$, and let $\widetilde V$ be the minimal resolution. For $k$ algebraically closed of characteristic zero the irreducible curves of geometric genus zero on $\widetilde V$ are precisely the 256 exceptional curves and the strict transforms of the 128 smooth plane conics of $V$ over $S=0$ and $D=0$. On $V$ itself the list consists of those 128 conics. In particular any $K(t)$-point of $V$ with nonconstant projective coordinates, for a characteristic-zero field $K$, gives a board with at most three distinct entries. Existence of an individual rational board with nine distinct squares is a separate arithmetic question. [D. Carlson, Theorem 1.1 and Corollary 1.2, aiXiv:2612.00004v1](https://aixiv.online/abs/2612.00004)

The dependencies are the local equations and resolution of the Kummer cover (Lemmas 2.1–2.3), the regular symmetric quartic and its vanishing on a rational normalization (§§3–4), the exhaustive classification of rational plane integral curves (§5), and the ranks and genera of their lifts (§6). The geometric inputs are extension in codimension two on a smooth surface, separability of maps of curves, elementary duality of plane curves, Kummer theory and tame Riemann–Hurwitz. All are algebraic. Below are independent ways to check the local extension, to invert the Gauss map, and to compute genus five by adjunction. The preprint is AI-derived. The status above records review of the written proof, without a claim of journal peer review or a full Lean formalization.

## Findings

- **Actual correction, outside Theorem 1.1.** An earlier version of the first review described a double pole along $m=0$. The plane tensor has a **simple pole on each of the nine lines**, including $m=0$. Equation (2) of the preprint has a factor $m$ in its numerator on the incidence variety. In the chart $S=1$, $\gamma=D/S$, dividing out that factor leaves coefficient $2\gamma(1-\gamma^2)$ of $(dm)^3d\gamma$ on $m=0$, before division by the remaining denominator. It is generically nonzero. Carlson's stated bound “order $\leq2$” is correct. If the differential induced on a genus-one normalization is nonzero, the transverse-crossing exclusion then applies also to the centre line at points on no other cell line. Indeed, the induced plane tensor would need order $-2$ at a simple branch point, whereas a single transverse simple pole gives order at least $-1$. The first review incorporates this correction in §§10.1–10.2. [First review](../../carlson/REPORT.md)
- **Wording in the preprint.** Remark 5.6 gives four affine points where “$\eta_4$ vanishes as a tensor”. These are the zeros of the **cleared numerator** in the chart $m=1$. The rational tensor has no regular value at these points since actual polar divisors pass through them. Appendix B's nonzero normal coefficient on an exceptional curve likewise concerns the ambient tensor. Its tangential pullback to that exceptional curve is zero.
- **Uncertain concerns.** None affecting Theorem 1.1. The dimension scan for other symmetric differentials in Remark 9.2 is outside this verdict.
- **Optional exposition.** The reduced denominator and binary-cubic Wronskian below give the same local proof at all eight triple points. The explicit inverse to the Gauss map gives a short explanation of exhaustiveness that also works on the web discriminant.

## The quartic with reduced denominator

The following supplementary derivations have status **written proof, unrefereed**. For $x=(m,S,D)$ and dual coordinates $c=(c_0,c_1,c_2)$ put

$$
A=c_1(c_1^2-c_0^2),\qquad B=c_2(c_2^2-c_0^2),\qquad
W(x,c)=\tfrac13 x\cdot(\nabla A(c)\times\nabla B(c)).
$$

On $x\cdot c=0$ the printed numerator $\widetilde N(x;c)$ equals $mW(x,c)$. This is a polynomial identity modulo $x\cdot c$, checked before substituting a tangent vector. Consequently

$$
\eta_4=\frac{W(x,x\times dx)}{\prod_{i,j}\ell_{ij}(x)}.
$$

At $x=(1,0,0)$ and $dx=(0,1,1)$ its value is $3$. The finite cover is generically separable, hence the pullback is nonzero. On the dual line $x^\perp$, three times $W$ is, up to a nonzero scalar from choosing a basis, the Jacobian determinant of the two restricted binary cubics $A,B$. This follows by the chain rule since the cross product of the two basis vectors is proportional to $x$.

At a generic point of a cell line the two restricted cubics share the root corresponding to that cell. If in binary coordinates they are $L f,L g$, their Wronskian has a factor $L^2$ (dehomogenize to see the cancellation of the terms involving $L'$). For fixed $x$, the linear map from tangent vectors to $x^\perp$ given by $v\mapsto x\times v$ identifies that factor with the normal differential $df$, where $f=0$ defines the cell line in a local chart. Thus modulo $f$ the numerator is divisible by $(df)^2$. Substituting $f=w^2$ cancels the only possible pole. The script also checks directly that the numerator modulo $f$ is nonzero on each line. If $x$ is a triple point, the two binary cubics have three distinct common roots. Their restrictions are proportional, allowing either to be identically zero, so **every** coefficient of $W(x,x\times dx)$ vanishes at $x$.

### Extension over the nodes

Away from a triple point at most two of the cell forms vanish. If two vanish they are independent local parameters, so adjoining their square roots gives a smooth chart. The other roots are étale units. At a triple point the vanishing forms satisfy $\ell_M=(\ell_P+\ell_Q)/2$. Choose a nonvanishing cell $d$ as chart denominator and put $U=\ell_P/\ell_d$, $V'=\ell_Q/\ell_d$. The coordinates $y_j=z_j/z_d$ are algebraic. The six nonzero coordinates give $2^6/2=32$ sign choices modulo common sign. Locally the remaining equation is $2y_M^2=y_P^2+y_Q^2$, an ordinary node. In its local ring $y_P,y_Q,y_M$ generate the maximal ideal since the differences of the nonvanishing roots from their values are in $(U,V')$ after multiplication by units.

In the blow-up chart $t=y_P$, $h=y_Q/y_P$ we have $U=t^2$ and $V'=t^2h^2$. Both $dU$ and $dV'$ are divisible by $t$. Every coefficient of the numerator is in $(U,V')$, contributing a further $t^2$. Thus the pulled-back numerator is divisible by $t^{2+4}$. The denominator has order exactly six at the generic point of the exceptional conic, from $U,V',(U+V')/2$. This proves regularity at that prime divisor for all $8\cdot32$ nodes. On the smooth resolution a locally free sheaf is the intersection of its height-one lattices in its generic fibre, so branch crossings and the points omitted by this blow-up chart introduce no further poles.

**Check on Carlson's formal argument (Lemmas 3.3 and 3.5).** The power series are expansions of algebraic tensors in the completed module of differentials, with termwise differentiation. On the uniformizing double cover the two base coordinates are quartic forms in $\xi$, and their differentials have cubic coefficients. The Jacobian $32y_Py_Qy_M$ is a nonzero polynomial. Hence the degree-$o$ part of a nonzero numerator remains nonzero after substitution, including as a symmetric tensor. Its lowest coefficient degree becomes $4o+3m'$ for tensor degree $m'$. The punctured regularity hypothesis ensures the pulled-back coefficients extend to $k[[\xi_1,\xi_2]]$ by normality. Removing the degree-$4e$ homogeneous denominator subtracts exactly $4e$ from the lowest degree in this domain. This justifies $\nu=4o+3m'-4e$. In the chart $\xi=(\zeta,\zeta h)$ and $Z=\zeta^2$, the exponents $\nu'+2j-m'$ of $\zeta$ are even by invariance and nonnegative when $\nu\ge m'$. Only this sufficient direction is required. Completion commutes with the blow-up by flat base change and detects divisibility in these charts by faithful flatness. The algebraic chart above proves the needed extension directly.

## Why the web list is exhaustive

Work in the function field of any irreducible plane curve, including one contained in the discriminant of the quartic. For a nonlinear curve write $a=S/m$, $b=D/m$, $p=db/da$, $u=ap-b$. The vertical and infinity lines are handled among the lines below. Now $du=a\,dp$. If $dp=0$, then $p$ and $b-pa$ are constants in characteristic zero, giving a line. Thus $dp\ne0$, and $u^2=1$ identically would contradict $du=a\,dp$. The tangent point in the dual plane is $(u:-p:1)$. Write $F=W((1,a,ap-u),(u,-p,1))$. Direct substitution gives

$$
F=2apu(p^2-1)+(u^2-1)(u^2-3p^2),\qquad
d(A/B)=-F\,dp/(u^2-1)^2 .
$$

For an integral curve $F=0$, so $A/B$ is a constant $\lambda\in k$. Conversely, if the Gauss image of a nonlinear curve lies in such a fibre, this identity makes it integral. No division by the web discriminant, choice of a local sheet, or smoothness of the plane image is involved.

There is an explicit inverse at the level of function fields. In $L=k(p,u)$ the derivative $du/dp$ belongs to $L$ since $L/k(p)$ is finite separable. Its value in $k(a,b)$ is $a$, and then $b=ap-u$ belongs to $L$ as well. Hence the Gauss image and the curve have the same function field. A linear relation between $p,u,1$ would either make $p$ constant or make $du/dp=a$ constant. The Gauss image is therefore a nonlinear component of the dual pencil member. This also covers envelopes and singular solutions.

In coordinates $(p:u:z)=(-c_1:c_0:c_2)$ the member is $u^2(p+\lambda z)=p^3+\lambda z^3$. For $\lambda\ne0,\pm1,\infty$ its function field is the quadratic extension given in $z=1$ by $y^2=(p+\lambda)(p^3+\lambda)$, with $y=u(p+\lambda)$. The quartic discriminant is $-27\lambda^4(\lambda^2-1)^2$, so the cover is connected and has four simple branch points and genus one. There is no lost line component from $p+\lambda z=0$ at these parameters. For $0,\infty$ the members split into three lines each. At $\lambda=\pm1$ the nonlinear factor is the smooth conic $c_1^2\pm c_1c_2+c_2^2=c_0^2$. Inverting its nonsingular symmetric matrix gives the two primal conics $4(S^2\mp SD+D^2)=3m^2$. Their Gauss images are exactly these conic factors, which proves the converse.

A line with dual point $c$ is integral for the cleared equation exactly when $c\times(\nabla A\times\nabla B)=0$. This equals $3(B\nabla A-A\nabla B)$ by Euler's identity. In $c_0=1$, with $P=c_1$, $Q=c_2$, the two conditions are $(Q^3-Q)(3P^2-1)=(P^3-P)(3Q^2-1)=0$. This gives the nine grid points and the four points $3P^2=3Q^2=1$. At $c_0=0$ one gets just the two coordinate points. These are precisely the nine cell lines, $S=0$, $D=0$ and $S\pm D=\pm\sqrt3\,m$. The original numerator has an extra $m$ on incidence, which only could add the centre line, already in the list.

The zero locus of the **whole reduced numerator** can also be read from the pencil. Its binary Wronskian vanishes identically in the tangent direction iff the restricted cubics are dependent (in characteristic zero the derivative of their ratio vanishes iff it is constant). Equivalently $x^\perp$ is a line component of a pencil member. The eight distinct such lines in the four reducible members correspond exactly to the eight triple points. Generically the web has four distinct directions: at $(1:2:4)$ its slope polynomial is $12p^4-96p^3+327p^2-480p+240$. Modulo 11 its remainder upon division by its monic derivative $p^3+5p^2+4p+1$ is $3p^2$, which is coprime to that derivative. The leading coefficient is nonzero. Curves on which directions coincide are already covered by the function-field calculation, and the genera of the curves inside the ramification divisor are checked separately below.

## Which curves lift

On the smooth resolution the normalization morphism $\nu:\mathbf P^1\to\widetilde V$ induces a map to $\operatorname{Sym}^4\Omega_{\mathbf P^1}=\mathcal O(-8)$. The image of the regular section is zero, including if $\nu$ meets or parametrizes an exceptional curve. A nonexceptional curve has one-dimensional image $\Gamma$ since $\pi$ is finite. If $\Gamma$ is outside the branch lines at its generic point, the induced plane tensor must vanish tangentially there by separability. Also $\Gamma$ has rational normalization by Lüroth's theorem. For $\Gamma$ equal to a branch line, use its reduced preimage directly.

To see exactly what Lemma 6.1 counts, use a nonzero cell as denominator at the generic point of $\Gamma$. The algebra of successive square roots of the eight ratios has dimension $2^8$. If the rank of their square classes in $k(\Gamma)^*/k(\Gamma)^{*2}$ is $r$, adjoining a basis gives a field of degree $2^r$. Each remaining root then splits into two choices, giving $2^{8-r}$ isomorphic field factors. Over a cell line first impose $z_c=0$ on the reduced support and use the seven remaining ratios. There are no components supported only over special points: the inverse image of a plane curve is cut out locally by one nonzero equation on the integral surface, so its components have dimension one and map dominantly by finiteness. Closures of the generic factors are exactly those components. The smooth projective models of their fields give their normalizations. This reasoning also applies when components meet at a node or branch point.

For a line image, its distinct intersection points partition the surviving forms into blocks. Each block gives an inertia vector. The vectors have disjoint support and their sum is the all-ones vector, giving rank $r=b-1$ in the quotient for $b$ blocks. On $\mathbf P^1$ even divisors of rational functions give squares up to constants, and the constants are squares in $k$. The local inertia order is two at every nontrivial parity vector by tameness and the algebraically closed residue field. Riemann–Hurwitz gives $2g-2=2^r(-2+b/2)$.

| Plane image | Number of images | Branch points | Rank | Components per image | Genus per component |
|---|---:|---:|---:|---:|---:|
| $S=0$, $D=0$ | 2 | 3 | 2 | 64 | 0 |
| $S\pm D=\pm\sqrt3\,m$ | 4 | 7 | 6 | 4 | 49 |
| Cell line $m\pm S=0$ or $m\pm D=0$ | 4 | 6 | 5 | 4 | 17 |
| Cell line $m\pm S\pm D=0$ | 4 | 5 | 4 | 8 | 5 |
| Centre line $m=0$ | 1 | 4 | 3 | 16 | 1 |
| $4(S^2\mp SD+D^2)=3m^2$ | 2 | 6 | 3 | 32 | 5 |

**An independent genus-five model.** Parametrize the minus-cross-term conic by

$$
(m,S,D)=\bigl(2(s^2+3t^2),\,s^2+6st-3t^2,\,2(s^2-3t^2)\bigr).
$$

These are a basis of the binary quadratics, so the parametrization is an isomorphism. Six cell sections are squares of linear forms up to constants. The remaining three, $q_0=m$, $q_+=m+S+D$, $q_-=m-S-D$, have six distinct simple roots in total. The script checks separability of their product, including the point at infinity. In the chart $t=1$ their square classes are independent by these six valuations, using a square section as projective denominator. A connected component has the projective model

$$
Y_i^2=q_i(s,t)\quad (i=0,+,-)\qquad\text{in }\mathbf P^4_{s,t,Y_0,Y_+,Y_-}.
$$

It is a finite cover of $\mathbf P^1$ of generic degree eight, with no point on $s=t=0$. The Jacobian has full rank: at most one $Y_i$ can vanish, and that equation has a nonzero derivative in the base direction at its simple root. It is a smooth complete intersection of three quadrics, with $\deg K=\deg\mathcal O(1)=8$ by adjunction. Its genus is five. The 256 generic sheets therefore give 32 such components. Changing the sign of $D$ gives the other conic.

Over $S=0$ the three square roots $y_j=z_{0j}$ satisfy $y_{-1}^2+y_1^2=2y_0^2$. Each of the other six coordinates has an independent sign relative to its $y_j$. The resulting 64 distinct linear planes each cut out the displayed smooth conic. Over $D=0$ transpose the indices. Every curve on $V$ has a unique strict transform birational to it, and every curve contracted by the resolution is one of its exceptional conics. This proves the claimed result on both surfaces. All arguments work in $k$ itself, including if $k$ does not embed in $\mathbf C$. For example, the constant-field assertion for a curve function field follows because a nonconstant element in characteristic zero is a separating parameter and has nonzero differential.

## Reproducible checks

**Status — computer algebra / numerics only.** Both scripts use deterministic exact polynomial and number-field arithmetic in SymPy. Run from the repository root with Python 3 and SymPy 1.14. Measured elapsed times were 6.4 seconds and 2.6 seconds respectively, excluding queue time.

~~~sh
python3 -B reviews/carlson-second/web.py
python3 -B reviews/carlson-second/lifts.py
~~~

[web.py](web.py) checks the global incidence identity, the nine branch lines, the first jet at all eight triple points, the line-criterion equations, the first integral, the quartic discriminant and the dual conics. [lifts.py](lifts.py) intersects all fifteen lines with the arrangement and verifies both complete-intersection models from the nine binary cell sections. Neither script uses data from the first review or the preprint's programs.

## Statements for Lean

[Wronskian.lean.draft](Wronskian.lean.draft) gives the incidence identity as a polynomial multiple of $x\cdot c$ and the multiplicity-two identity for a Wronskian with a common linear factor. The draft has not been compiled. Squarefreeness of $q_0q_+q_-$ can also be expressed as a polynomial Bézout identity. Promotion of the full theorem would additionally require the geometric inputs listed above.

## Next

1. Use Theorem 1.1 as the genus-zero classification on the nine-square surface.
2. Use the simple-pole expression in subsequent genus-one work. Any application of the transverse-crossing exclusion must establish nonvanishing of the induced tensor on the curve in question.
