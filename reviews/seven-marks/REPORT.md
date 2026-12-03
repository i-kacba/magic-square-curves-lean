# Referee report on the seven-square marks model

The birational model and the finite exclusion at 37 both check out. Theorem 4.4 is valid for curves with constant function-field D-class after filling in the normalization argument at the known board. The constant class must be 154 even if the curve is initially allowed to be singular at the board. The proof gives no restriction on all curves with varying D-class. [Report under review](../../seven/marks/REPORT.md) · [Earlier marks digest, §4](../../prior/heights/REPORT.md#4-seven-squares)

| Claim | Verdict | Status of the citable result below |
|---|---|---|
| Proposition 1, birational model and Bremner–Sallows coordinates | Confirmed with caveats. The maps are mutually inverse on a chart. Compactification and branch assertions require specifying the model. | written proof, independently refereed |
| Theorem 4.4, all directions at fixed D-class | Confirmed with a proof correction. A point on a singular curve need not lift rationally to its normalization. Here independence of the marks and the étale chart give the rational lift. The sieve needs only a subgroup of order 18. | written proof, independently refereed |
| Small-direction genera $5,9,21$ | Confirmed by replaying the exact divisor computation and reviewing the branch and quotient arguments. | computer algebra / numerics only |
| Lemma 3.2 and partial centre floors | Confirmed. The opposite-pair floor applies to the kept offsets. Complete rows also give a step floor using their own middles. | written proof, independently refereed |
| Theorem 2.1, dependence inequality and known pair | Confirmed. Local magnitudes and (D) hold, with a sign convention in the real-place display. Independence follows from exact comparisons. | written proof, independently refereed |
| $E_{154}(\mathbf Q)$ | Confirmed by PARI rank bounds and a separate saturation calculation. Neither a positive floating determinant nor the points returned by `ellrank` certify a basis. | computer algebra / numerics only |
| Caro–Garcia-Fritz Theorem 1.2 | Confirmed as a classification on the full-axis surface in $E^3$. Its direct use for a curve of boards requires the untwisted mark map, which is available at constant D-class. | written proof, independently refereed |

## Statements that can be cited

### 1. The birational maps

The four configurations are `7a`, `7b`, `7d` and `7g`. Work with two complete rows $i_0<i_1$, using a signed permutation of the board coordinates to make them rows of step $D$. Write $F(u)=u(u^2-1)$ and

$$
p(u)=\tfrac12\big(u^2-2u-1,\ u^2+1,\ u^2+2u-1\big),\qquad
\phi(u)=\frac{(u^2+1)^2}{4F(u)}.
$$

The three squared entries of $p(u)$ are $F(u)(\phi(u)+j)$ for $j=-1,0,1$. For any row of signed roots $(a_-,a_0,a_+)$ with nonzero step $D$, put

$$
u=\frac{(a_-+a_0)(a_0+a_+)}D,\qquad
\lambda_A=\frac{2a_0}{u^2+1}.
$$

Then the row equals $\lambda_A p(u)$, with $D=\lambda_A^2 F(u)$. Indeed, if $r=a_-+a_0$ and $q=a_0+a_+$, then $2a_0=r+D/r=q-D/q$ and $u=rq/D$. Thus $u(q-r)=q+r$, giving $q/r=(u+1)/(u-1)$ and the displayed row. Define $v,\lambda_B$ for the second row in the same way. If the seventh root is $z$, set

$$
s=F(u)\lambda_A/\lambda_B,\qquad t=z/\lambda_A.
$$

This gives $s^2=F(u)F(v)$ and $t^2=F(u)h(\phi(u),\phi(v))$, where $h(X_A,X_B)=2X_A-X_B+j$ for rows $0,1$ and the remaining cell $(-1,j)$, or $h(X_A,X_B)=(X_A+X_B)/2+j$ for rows $-1,1$ and the remaining cell $(0,j)$. These formulas arise by linear interpolation of the row middles $DX_A,DX_B$.

The inverse, in projective root coordinates, is

$$
\big[\,p(u),\ (F(u)/s)p(v),\ t\,\big].
$$

It gives $D=F(u)$ for this choice of root scaling, so $[D]=[F(u)]$ in the rational square-class group. It also proves the birational assertion directly, without assuming that adjoining two subsequent square roots has degree four. Dropping $t$ gives the Kummer model of $E\times E$, with $E:y^2=x^3-x$. The statements are on the chart where the denominators are defined. On a completed base the branch criterion is odd valuation of the radicand. The affine equation alone does not describe the branch divisor on every resolution.

At the known board, choose signed rows $(205,425,-565)$ and $(-23,373,527)$ and seventh root $289$. The resulting coordinates are

$$
(u,v,s,t)=\left(-\tfrac7{11},\tfrac{25}{11},\tfrac{2520}{1331},\tfrac{289}{605}\right),\qquad
F(u)=154\,(6/121)^2.
$$

These choices give the halves $G_1=(-98,1176)$ and $G_2=(350,5880)$ after rational square scaling to $D=154$. In particular

$$
2G_1=(7225/36,-393805/216),\qquad
2G_2=(139129/900,-4521133/27000).
$$

Changing root signs changes the halves by independent signs and 2-torsion. Both operations preserve the seventh-cell function of the doubled abscissae, with a sign change of direction coordinates if needed. [Exact check](audit_marks.py)

### 2. Theorem 4.4, with the normalization argument

**Citable statement.** Let $C$ be a geometrically integral $\mathbf Q$-curve on the seven-square model of the known board, through any of the projective root points over that board. If its geometric genus is at most one, the class of $F(u)$ in $\mathbf Q(C)^\times/\mathbf Q(C)^{\times2}$ does not come from $\mathbf Q^\times/\mathbf Q^{\times2}$. In particular there is no such curve carrying infinitely many admissible boards with fixed function-field D-class. Here a curve is a positive-dimensional curve in the board model and the rational functions may be interpreted on its normalization.

1. For a class $c$ the auxiliary cover of the birational chart is obtained by adjoining $\sqrt{F(u)/c}$. It is the chart of
   $$W_c:\quad w^2=c\,h\big(x(2A')/c,x(2B')/c\big),\quad (A',B')\in E_c^2,$$
   where $E_c:y^2=x^3-c^2x$. If $\alpha=c^2\sqrt{F(u)/c}$, the half-points on this chart are $(cu,\alpha)$ and $(cv,c^3s/\alpha)$, with $w=c^2t/\alpha$. The deck involution simultaneously negates $A',B',w$. Over the known board this cover is étale, with two distinct geometric points. The completed normal model of $W_c$ over $E_c^2$ is finite, so an integral curve on it with nonconstant board image has nonconstant image in $E_c^2$. A rational curve cannot have such an image. The image of a genus-one normalization is a translate of an elliptic subgroup, since maps from an elliptic curve to an abelian variety are translations of homomorphisms after choosing origins over the algebraic closure.
2. If the class on $C$ equals $c$, a component of its lifted curve is birational to $C$ over $\mathbf Q$. Its image is a $\mathbf Q$-defined translate $T$ of a $\mathbf Q$-defined subgroup $H$ of $E_c^2$. A nonzero projection $H\to E_c$ and its dual exhibit $H$ as the image of a map $E_c\to E_c^2$ over $\mathbf Q$. The two coordinate endomorphisms are integers since $\operatorname{End}_{\mathbf Q}(E_c)=\mathbf Z$. Dividing them by their gcd gives the same subgroup. The resulting primitive parametrization $Q'\mapsto([a]Q',[b]Q')$ is an isomorphism by Bézout. This handles both axial directions and all multiples of a primitive direction.
3. At least one of the two points above the known board is on the chosen $\mathbf Q$-component. If $c$ differed from 154 modulo squares, Galois would exchange them, so both of their images would lie on $T$. After identifying $E_c$ with $E_{154}$ over the quadratic field, their difference in $E_{154}^2$ is, up to signs, $(2G_1,2G_2)$. This gives $[b](2G_1)=[a](2G_2)$ after absorbing signs into the slope. The exact height inequality below proves independence, a contradiction. Alternatively, the images of $[4]G_1,[4]G_2$ in $E_{154}(\mathbf F_{37})$ generate a group of order nine and exponent three. Reducing the relation after doubling would force $3\mid a,b$. Thus $c=154$ modulo squares. Both points above the board are rational. At either point the map to $E_{154}^2$ is étale because $w$ is nonzero there. The reduced lift of the smooth translate is smooth at that point, so the normalization really has a rational point. This supplies the missing inference for a possibly singular $C$.
4. Translate origins to the known rational point and to $(G_1,G_2)$, with root signs changed as above. Write $C'$ for the normalized genus-one lift. It has a based isogeny $\psi$ of degree 1 or 2 onto the translate parameter $E_{154}$. The dual isogeny shows $2E_{154}(\mathbf Q)\subseteq\psi(C'(\mathbf Q))$. Accordingly
   $$2x(P_0+[4a]R)-x(P_1+[4b]R)-154\in\mathbf Q^{2}\cup\{0\},\qquad
   P_0=2G_1,\quad P_1=2G_2,$$
   for every $R$ away from the poles. Changing the halves by 2-torsion leaves $P_0,P_1$ and this test unchanged.
5. The rational points $G_1,G_2$ reduce to generators of a subgroup of order 18 and exponent 6 over $\mathbf F_{37}$. Every element of that subgroup is the reduction of some rational $R$ irrespective of the index of the rational subgroup. Test all residue pairs modulo 6 at the subgroup points where both abscissae are finite. A nonzero nonsquare is an obstruction, since reduction at such finite points preserves integrality and squares. The survivors are $(0,0),(0,3),(3,0),(3,3)$. Each forces $3\mid a,b$, so none comes from a primitive direction. Adding the reductions of rational 2-torsion gives the entire order-36 group $E_{154}(\mathbf F_{37})$. The test uses $[4]R$, so the 2-torsion has no effect. [Independent addition-law and square test](audit_marks.py) · [Original sieve](../../seven/marks/sieve_directions.sage)

A shorter certificate uses two elements $R=(2,11),(2,26)$ of the order-18 subgroup. Since $[4]R$ has order three, only residues modulo 3 matter. The two values of the seventh cell, in that order, are below. Every residue pair except $(a,b)=(0,0)$ has a value in the nonsquare set $\{14,15,17,24,35\}$.

| $a\backslash b$ | 0 | 1 | 2 |
|---|---|---|---|
| 0 | $(1,1)$ | $(21,14)$ | $(14,21)$ |
| 1 | $(15,4)$ | $(35,17)$ | $(28,24)$ |
| 2 | $(4,15)$ | $(24,28)$ | $(17,35)$ |

**Small directions.** On $E_{154}$ put $g(Q)=2x(P_0+[a]Q)-x(P_1+[b]Q)-154$. All poles are even for these directions. The geometric odd-place counts for $(1,0),(0,1)$, $(1,\pm1)$ and $(1,\pm2),(2,\pm1)$ are respectively 2, 4 and 10. Pullback by étale $[2]$ multiplies the branch counts by four. Riemann–Hurwitz gives genera 5, 9 and 21 of the normalized connected lifts. These are also the genera of their images on the seven-square model. The translates $T$ and $-T$ are distinct by independence of the known pair, so the involution identifies the two different translates and is generically one-to-one on the lift over either one. In general the formula is $1+2r$ if there are $r>0$ odd places of $g$. If $r=0$, a connected geometric unramified double lift has genus one, and a geometrically split lift has two genus-one components. The formula uses valuations, including poles. For integer slopes the abscissa terms only have double poles and any coincident pole sees an even Laurent series for each term. In particular a nonzero branch count on the elliptic base is even, giving genus at least five for the rational translates through the known board. [Exact genus computation](../../seven/marks/directions.sage)

**Varying twist.** The assertion about translates is for the finite cover of the abelian surface, or a curve of the board surface that lifts to it without increasing genus. A rational curve on the board model can map to a rational curve on the Kummer surface while its pullback to $W_c$ has higher genus. For a curve $\Gamma$ on the Kummer model the connected geometric double lift has genus $2g(\Gamma)-1+b/2$, where $b$ counts odd places of $F(u)h$ on the normalization. In the split case each lift has genus $g(\Gamma)$. The translate argument imposes no general prohibition on these low-genus Kummer lifts with varying class. A separate consequence of the proof concerns a single class at a time.

**Fixed-class points on a varying-class curve** (`written proof, unrefereed`). On any geometrically integral $\mathbf Q$-curve through the known board, only finitely many admissible points have any prescribed D-class $c$. If there were infinitely many, their rational lifts to the finite chart of $W_c$ would give a geometrically integral $\mathbf Q$-component with infinitely many rational points. It dominates the curve, so its closure contains a lift of the known board. Its normalization has genus at most one by Faltings. The translate argument of steps 2–5 applies directly to this component. The lift can have degree two over the original curve. This leaves the possibility of infinitely many points spread among distinct classes.

### 3. Primitivity and local congruences

For every choice of two released cells there is a complete row and a complete column. Their differences give $S,D$ as integer combinations of kept cells. One kept cell then gives $m$. After clearing rational square denominators, any common prime of $m,S,D$ divides all kept roots, so the common factor can be removed by division by its square. This gives a primitive integral representative.

A length-three integral progression of squares has difference divisible by 4 and by 3. If its roots are odd, its difference is divisible by 8. The complete row and column of a primitive board meet in a kept cell, so their two progressions have one common residue modulo 4 and cannot both consist of even roots. It follows that $24\mid S,D$. The common residue of all cells is the residue of an odd square prime to 3, hence 1 modulo 24. This proof uses only the crossing of a complete row and column. The independent enumeration takes the kept squares as constraints for all 36 labelled choices, with no assumed step divisibility, and checks modulo 8 and 3. [Congruence audit](audit_marks.py)

For a distinct board with centre $e^2$, each surviving pair of opposite squares yields a distinct positive representation $X^2+Y^2=e^2$, $X>Y>0$, with absolute offset $2XY$. Thus two pairs force $e\ge25$ and three force $e\ge65$. The count of representations is $(\prod_{p\equiv1\bmod4}(2v_p(e)+1)-1)/2$. For such an offset, $X\le e-1$, giving $2XY\ge2(e-1)\sqrt{2e-1}$. These bounds apply to the offsets actually represented by opposite kept cells and to shapes with kept centre. The lower floor applies to `7b`, `7c`, `7d` and `7e`. The higher one applies to `7a` and `7f`. The centre is released in `7g` and `7h`. For every complete row the same calculation with centre $M_k$ gives $|D|\ge T(\sqrt{M_k})$, where $T(e)=2(e-1)\sqrt{2e-1}$. This row bound uses the row middle even when the board centre is released. With two complete rows at least one middle is at least $m$. Therefore $|D|\ge T(e)$ on a two-mark axis when the centre $m=e^2$ is kept, even if its own D-offset pair is absent.

### 4. Heights and the Mordell–Weil group

Use $\hat h=\frac12\lim_{n\to\infty}4^{-n}h(x([2^n]P))$. For distinct row middles $M_i,M_j>D>0$ on a primitive board, Theorem 2.1(a)–(d) holds. The normalized abscissae of the marks have odd numerator and even denominator. The same parity holds for the normalized abscissa of a finite nonzero double away from 2-torsion. In the duplication formula, if both primitive inputs are odd then exactly a factor four cancels and the reduced denominator is even. If they have opposite parity, there is no cancellation and the denominator is even. For all subsequent doubles, the change in the logarithmic height from its degree-four main term is $2\log(1+\min(|X|,1/|X|)^2)$. Summing gives $0\le \xi\le(\log2)/3$ and justifies the error terms for both the original marks and their sum and difference.

For an odd prime dividing both steps, both formal parameters have the same depth and the difference of the two signed depths is $v_p(S)$ in absolute value. When the prime divides $D$ alone the depth difference is zero. When it divides $S$ alone, the chord formula gives a depth difference of $v_p(S)-\min(v_p(S),\max_jv_p(m+jD))$. The other odd primes contribute zero. At 2, the quotient of the two formal parameters is a rational odd unit, so exactly one of the sum and difference has extra valuation 1. The resulting depth difference is $v_2(S)-2+v_2(i-j)$. Both the formal-group and chord calculations yield the stated $|A_p|$ after multiplying the difference of the depths by $\tfrac12\log p$.

At the real place use the **signed** $2Y_iY_j$ in $X(P_i\pm P_j)=(B\mp2Y_iY_j)/(X_i-X_j)^2$. Taking the absolute value of the log-ratio gives the displayed formula with $C=2|Y_iY_j|$. Both marks are in the identity component since $X_i,X_j>1$. On the known board the signed finite coefficients $4A_p/\log p$ at $p=2,3,7,13,19$ are $-2,2,-2,2,-2$, respectively. All other finite coefficients vanish. The original script reproduces $2\langle P_0,P_1\rangle\approx-1.073234723608$ in comparison with PARI.

In (D) the exact input is $(M_0/g_0,M_1/g_1)=(7225,139129)$, $G_S=1$, and $|i-j|=1$. Both logarithms on the left exceed $12\log 2$. The upper bound on the right is less than $10\log 2$ since $2(M_0+M_1)=639508<2^{20}$. Thus the pair is independent using only integer comparisons and the proven height inequalities. The decimal values $10.2582$ and $6.1066$ are illustrations. [Independent local and inequality checks](audit_marks.py) · [Original pairing check](../../seven/marks/pair_gram.py)

PARI returns `ellrank = [2,2,0,[G1,G2]]` and torsion invariants $[2,2]$. In particular its rank upper bound is two. The exact independence above supplies the lower bound. Sage's `gens(proof=True)` returns the stated points with certainty. The independent check saturates the given subgroup with the computed bound rather than a user-supplied prime cutoff. Eclib gives a saturation index bound of 2 for points of good reduction, adds only the Tamagawa prime 2, and proves 2-saturation using primes up to 17. The returned index is 1. This distinction matters for other classes: PARI `ellsaturation(E,V,100)` only rules out index primes below the bound and does not upgrade a lower-rank search to a complete Mordell–Weil computation. Moreover the modular proof of Theorem 4.4 can use the two exhibited rational points even without any full-group result. [Rank and saturation audit](audit_rank.sage) · [PARI elliptic curve manual](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html)

### 5. The full-axis result of Caro and Garcia-Fritz

The quoted classification in Theorem 1.2 matches the primary text. Its surface is the inverse image in $E^3$ of the projective closure of $\sum c_i x_i=0$. No rational curve lies in an abelian variety, and an elliptic curve in $E^3$ is isogenous to $E$ by a nonconstant projection. This explains why the theorem classifies all genus-one curves on that surface. For $E:y^2=x^3-x$ and $(1,-2,1)$, the boundary case is (a), the constant middle coordinate with $x=0$ and quarter-turn on the two ends is (b), and (c) has equal abscissae. Case (d) is absent. Thus that surface has no low-genus curve on its positive distinct chart.

Seven required squares cannot give all three marks of a parallel full axis, since one released cell already destroys one mark. Two marks impose no three-term progression of abscissae on a single $E$ generically. The theorem does not classify the two-mark double covers. Its method of comparing poles may still be applied to a different functional equation. Even for nine squares, a curve on the board surface with varying twist may map to the full-axis surface only after a double cover that raises the genus. The full-axis classification alone cannot be quoted as a claim about every low-genus curve of boards. [Caro–Garcia-Fritz, Theorem 1.2 and §2.1](https://arxiv.org/abs/2310.17592) · [Earlier model of the compositum](../../prior/heights/REPORT.md#1-dictionary)

### Check of the earlier two-term profiles

The three profiles in the earlier digest have proper plane parametrizations because the parameter $x$ is recovered as the abscissa of the undoubled mark. After choosing a common square-coordinate scaling over the algebraic closure, the doubled row consists of squares. The other complete row has the three classes with odd supports $\{0,-1\}$, $\{-1,1\}$ and $\{0,1\}$ in the parameter line. Any two generate a rank-two space and use all three places. The three remaining cell polynomials, up to constants, are
$$
\begin{aligned}
&-x^4+4x^2+1+2j(x^3-x),\\
&7x^4-10x^2-1+4j(x^3-x),\\
&5x^4-2x^2+1+8j(x^3-x),
\end{aligned}
\qquad j=-1,0,1,
$$
one row of the display for each profile. Within a profile the quartics are coprime in pairs because their differences are multiples of $x(x^2-1)$ and none vanishes at $0,\pm1$. Modulo 3 the three formulas agree up to sign. For $j=0$ the derivative is proportional to $x(x^2+1)$ and has no common factor with the quartic. For $j=1$ the derivative is proportional to $(x+1)(x^2-x+2)$ and the quartic is nonzero modulo both factors. The case $j=-1$ follows by sign change of $x$. Thus each quartic supplies four new simple geometric branch points and one independent square class.

Keeping both full rows and $t$ further cells yields rank $2+t$ and $3+4t$ branch places, hence genera $7,29,89$ at $t=1,2,3$. For alternate subsets of size seven or eight, keeping two extra cells still leaves at least two cells of the undoubled row. Keeping three extra cells leaves at least one undoubled-row cell with seven cells total, yielding rank at least four and at least fourteen branch places. With eight cells total at least two such cells remain. This verifies the minima in the earlier digest. The six-square family itself is rational, since the two square conditions for the undoubled row can be written $y^2=1+1/x$ and $z^2=1-1/x$, giving $y^2+z^2=2$. [Earlier profiles](../../prior/heights/REPORT.md#43-direct-consequences-ours-unrefereed) · [Earlier check](../../prior/heights/seven_marks.py)

## Defects and gaps to correct

1. **Theorem 4.4 needs the rational point on the normalization.** Merely being over a rational board does not in general put a rational point on a normalized lift of a curve. Use the independence and translate argument in §2 above. State the constant-class hypothesis at the function-field level and allow either sign lift of the known board. [Subject §4](../../seven/marks/REPORT.md#4-marks-as-sections-the-test-on-the-known-board)
2. **The image at 37 is mislabeled.** The order 18 is correct for the subgroup actually enumerated. The full image has order 36. Correct the name in the statement, reproduction and Lean brief. The four allowed residue pairs and the conclusion are unchanged. [Finite check](audit_marks.py)
3. **The real-place addition formula uses a signed product.** The absolute-value identity is correct. Keep either the positive-root sign convention in the addition formula or use $2Y_iY_j$ before taking the magnitude. The normalized height comparison for the sum and difference only needs the doubling parity argument, not row middles attached to those points. [Subject §2](../../seven/marks/REPORT.md#2-the-pair-gram-identity)
4. **The height inequality cuts out a necessary region for dependence.** A relation with rank one follows there only for a pair already known to be dependent. For the step floor, cite the calculation with a complete row's middle when the board-centred D-offset pair is released, as happens in orbit 8 after transposition to two complete outer rows. [Subject §§2–3](../../seven/marks/REPORT.md#3-local-facts-orbit-by-orbit)
5. **Scope of the full-axis citation.** Restrict the positive-distinct statement to the surface in $E^3$ and to board curves whose relevant mark map is available without a genus-increasing twist. [Subject §3a](../../seven/marks/REPORT.md#3a-carogarcia-fritz-theorem-12)

## Uncertain claims and optional wording

- The earlier digest's rank-forcing inequality with a factor $1/5$ is presented as a sketch using the older three-mark height bounds. The stated checks prove the pair bound (D). The separate inequality for a seven-square pair needs its additional lower-bound argument. Likewise the asymptotic independence example in §2 needs a comparison of the two logarithmic row sizes or further arithmetic. Neither statement is used for the known board. [Earlier digest §4.3](../../prior/heights/REPORT.md#43-direct-consequences-ours-unrefereed) · [Subject §2](../../seven/marks/REPORT.md#2-the-pair-gram-identity)
- The relation-curve script reproduces genera 7, 15 and 23 for the stated directions. The two large searches were read as searches within the prescribed boxes and available generators. Their full runs were outside the checks needed for Theorem 4.4. The value 100 in the multi-class search is a saturation cutoff. [Relation curves](../../seven/marks/relation_curves.sage) · [Fixed-class search](../../seven/marks/twist_search.sage) · [Class scan](../../seven/marks/twist_scan.sage)
- State degree bounds and quotient geometry on a specified normal or smooth model. The fixed-class real construction needs a curve meeting the admissible locus. Positive rank by itself allows infinitely many rational points and distinct nonzero boards when the algebraic excluded set is finite on the curve. Positivity, if required, is a condition on the real locus.

## Reproduction

From the repository root, using Python and the project Sage wrapper:

    python3 -B reviews/seven-marks/audit_marks.py
    sage reviews/seven-marks/audit_rank.sage
    sage seven/marks/directions.sage bremner 5
    .venv/bin/python -B seven/marks/pair_gram.py

The stand-alone Python computation uses exact addition on the finite and rational curves, checks the chart, congruences and local Gram coefficients, and prints a two-witness version of the modular certificate. The rank script separates rank bounds from saturation. The subject genus script counts odd places of the elliptic function field divisor, including infinity. It reproduced every listed small-direction genus. The separate implementation using the norm to $\mathbf Q(x)$ remained pending after a bounded wait for shared compute capacity. No random seed is needed.

## Statements for Lean

1. Certify the signed-row map and its inverse by polynomial identities, and evaluate the chart and doubled marks at the known board.
2. Certify the 36 congruence computations, the exact logarithmic comparison via integer powers, and the addition-law certificate over $\mathbf F_{37}$.
3. State Theorem 4.4 with named algebraic-geometric hypotheses for maps to an abelian surface, the dual isogeny and specialization at a smooth rational point.

## Next

1. Incorporate the normalization repair and correct the subgroup label before promoting the statement of Theorem 4.4. Independently check the consequence for a single class on an arbitrary curve through the known board.
2. Describe the centre floors by surviving offsets and the step floor by complete rows. Keep the varying-twist classification on the Kummer model and its square-root lift.

