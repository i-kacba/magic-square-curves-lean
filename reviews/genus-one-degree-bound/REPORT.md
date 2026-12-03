# Referee report on the genus-one degree bound

**Verdict — confirmed with stated caveats.** The node-branched double cover exists, Miyaoka's printed proof supports Remark G for the divisors used here, and the degree bounds follow. The local square root in the source must be treated as meromorphic at nodes over the centre line. The proof uses the extension of function fields and the conclusion survives. An independent integer scan and a two-interval rational certificate cover every degree.

## Statement safe to cite

**Degree bound — written proof, independently refereed.** Over an algebraically closed field of characteristic zero, let \(V\subset\mathbf P^8\) be the surface of nine square roots of the cell forms \(m+iS+jD\) for \((i,j)\in\{-1,0,1\}^2\). Write \(Y\to V\) for its minimal resolution. For every integral curve \(C\subset Y\) whose normalization has genus one, its image \(\Gamma\subset\mathbf P^2\) is a curve of degree \(d\le152\). If \(S_1\) is the sum of the multiplicities of \(\Gamma\) at the eight triple points of the cell lines, then for \(S_1=0,\ldots,12\) the respective upper bounds on \(d\) are
\[
4,\ 5,\ 6,\ 7,\ 7,\ 8,\ 9,\ 10,\ 11,\ 12,\ 12,\ 13,\ 14.
\]
This includes singular curves, curves incident with exceptional curves with arbitrary multiplicities, and curves whose image is a cell line. In particular \(d\le4\) when \(C\) misses the exceptional locus, since every point of \(V\) over a triple point is a node. The proof is over \(\mathbf C\). Over another algebraically closed field of characteristic zero, descend the curve and its normalization to a finitely generated field and embed that field in \(\mathbf C\). Geometric genus, degree and multiplicities are preserved.

The inputs are the explicit double cover below, Miyaoka's Theorem 1.3(i) and Remark G, projection and blow-up intersection formulas, Riemann–Hurwitz, and the exact inequalities and computation below. The source under review is G1-B at tag v0.8.3. [G1B_NOTE.md, §§1–5](https://github.com/drew2apps/magic-square-of-squares-lean/blob/0f3cc52ce8ebd739d6725d75904b8b6d2a2814a5/experiments/genus1_bound/G1B_NOTE.md) · [Miyaoka 2008, pp. 404 and 408–416](https://www.kurims.kyoto-u.ac.jp/~prims/pdf/44-2/44-2-15.pdf)

## The even set and the smooth cover

**G1-Z — written proof, independently refereed.** The normalized square-root cover of \(V\) given by
\[
F=\frac{\prod_{P}(z_{a_P}+\mathrm i z_{c_P})}{z_{00}^{\,8}}
\]
is integral and smooth projective, étale over \(V_{\mathrm{sm}}\), and has one point over each node. Here \(P=(a_P,b_P,c_P)\) runs over the eight progressions of cells with midpoint \(b_P\), and \(\mathrm i^2=-1\).

The degree of \(\pi:V\to\mathbf P^2\) is \(2^8\) because the square classes of the eight noncentral cell forms divided by the central form have independent valuations modulo two at their respective cell lines. The coordinatewise squaring map is finite flat in the standard projective charts, so generic integrality gives integrality of \(V\). An exact cross-product count gives twelve double points and eight triple points, with the triple points indexed by the progressions. On a projective chart setting a root coordinate outside the vanishing cells to 1, all remaining nonzero root coordinates can be solved as analytic units locally. At a double point the two vanishing roots are smooth local coordinates. At a triple point the vanishing roots satisfy \(z_a^2+z_c^2=2z_b^2\), giving one ordinary double point for each of the \(2^6/2=32\) choices of the other roots up to overall sign.

As divisors of hyperplane sections, \(\operatorname{div}(z_{a_P}+\mathrm i z_{c_P})=2R^-_{b_P}\), where \(R^-_{b_P}\) is the reduced union of components of \(z_{b_P}=0\) on which \(z_{a_P}+\mathrm i z_{c_P}\) vanishes. The two conjugate factors multiply to \(2z_{b_P}^2\). At the generic point of each component of \(z_{b_P}=0\) that root is a uniformizer, both endpoint roots are nonzero and exactly one of the conjugate factors vanishes. Thus
\[
\operatorname{div}_V(F)=2\left(\sum_P R^-_{b_P}-4\operatorname{div}(z_{00})\right).
\]
On the smooth locus regular local rings are factorial, so locally \(F\) is a rational square times a unit. The square-root normalization there is étale.

At a node \(x\) over \(P\), write \(A=z_a+\mathrm i z_c,\ B=z_a-\mathrm i z_c,\ W=\sqrt{2}\,z_b\). The local ring has \(AB=W^2\). The minimal resolution is the blow-up of its vertex, with charts of the form \(B=At^2,\ W=At\), and the analogous chart interchanging \(A,B\). In the first chart the exceptional curve \(E_x\) has equation \(A=0\). For any different progression \(Q\), if its midpoint lies outside \(P\) its factor is a unit at \(x\). If the midpoint belongs to \(P\), both endpoints lie outside \(P\), since distinct grid lines share at most one cell. The factor is then a unit or the midpoint root squared times a unit. The denominator is a rational square on the chosen chart even when the centre root vanishes. Thus in the meromorphic function field at \(x\),
\[
F=A\,U\,H^2
\]
with \(U\) an analytic unit and \(H\) a meromorphic function on the node. The exceptional valuation of \(F\) is odd. Together with the even valuations away from the exceptional curves this gives \(\operatorname{div}_Y(F)=2T+\sum_x E_x\) for an integral divisor \(T\). In particular \(\sum_x E_x\) is twice the divisor class of \(-T\), and \(F\) is nonsquare.

The node is the quotient of a smooth germ with coordinates \(p,q\) by \((p,q)\mapsto(-p,-q)\), via \(A=p^2,\ B=q^2,\ W=pq\). The unit \(U\) has an analytic square root on the quotient because \(U(x)\ne0\). The extension by \(\sqrt F\) is therefore the extension by \(p\), whose integral closure is the smooth germ. Normalization is finite and \(V\) is projective, so \(Z\) is projective. Blowing up the 256 points over the nodes gives \(Z'\). In the blow-up chart \((p,t=q/p)\) the lifted involution sends \(p\mapsto-p\) and fixes \(t\), and the quotient map to \(Y\) is \((p,t)\mapsto(A=p^2,t)\). The resulting double cover \(\phi:Z'\to Y\) is branched exactly on \(\sum E_x\) and pulls back \(E_x\) to \(2e_x\) for the corresponding \((-1)\)-curve \(e_x\).

Adjunction for the six quadrics gives \(K_V=\mathcal O_V(3)\), with \(2K_V=\pi^*\mathcal O_{\mathbf P^2}(3)\). The nodes are crepant, and \(K_Z\) is the pullback of \(K_V\) by the double cover. The Euler numbers of the base strata off the lines and on the punctured lines are \(13\) and \(-30\). Weighting these and the double and triple points by their fibre cardinalities gives \(e(V)=256\cdot13-128\cdot30+64\cdot12+32\cdot8=512\). Resolving a node increases the Euler number by one. For the double cover \(e(Z)=2e(V)-256=768\). This gives \((K^2,c_2)=(576,768),(1152,768),(896,1024)\) on \(Y,Z,Z'\), respectively. All three are smooth projective surfaces of Kodaira dimension two.

## Miyaoka's inequality for the orbit divisors

On a smooth projective surface \(X\) of nonnegative Kodaira dimension, Miyaoka's Theorem 1.3(i) gives
\[
M_X(\alpha)=\frac{\alpha^2}{2}(L^2+3K_X L-6h)
             -2\alpha(K_X L-3h)+3c_2(X)-K_X^2\ \ge 0,
\qquad 0\le\alpha\le1,
\]
where \(L\) is an irreducible curve and \(h=g(\widetilde L)-1\). Remark G, p. 408, allows a reduced divisor with \(h=\sum_i(g(\widetilde L_i)-1)\). The theorem states the real range, with rational \(\alpha\) used in the proof and the extension following by continuity. The smoothness condition is on \(X\). The inputs for (i) allow singular \(L\) and nonminimal \(X\). The proof chooses an effective \(\mathbf Q\)-divisor representing \(K_X\), available from a section of a positive multiple of \(K_X\).

The proof in §§2–3 works for the reduced, possibly disconnected divisors here. Blow up all singular points of \(L\), including intersections of distinct components, then resolve the total divisor by point blow-ups. The exceptional curves over each original singular point form a tree and the strict transforms of the components of \(L\) become smooth and disjoint. On p. 412 the fractional residue target along the strict transform is the direct sum of the targets on the disjoint strict transforms. The determinant calculation uses their sum, and the relative Zariski decomposition and nef reduction have support in the exceptional divisor. The Euler term \(e(X)-s\) on p. 413 is the Euler number of the complement of the exceptional divisor, with \(s\) the number of original singular points. The adjunction terms on pp. 413 and 415 are calculated on the disjoint smooth strict transforms, giving \(2h\). In particular Proposition 3.5 uses
\[
L^2+K_XL-\sum_j m_j(m_j-1)=2h
\]
by adjunction on those transforms and the change under each blow-up of multiplicity \(m_j\). The multiplicity estimates and nef reduction use the exceptional configuration and hold after this substitution. This is the part of the proof ending in (i) on p. 415. [Miyaoka 2008](https://www.kurims.kyoto-u.ac.jp/~prims/pdf/44-2/44-2-15.pdf)

## Intersections, ramification and scope

As every curve contracted by \(Y\to V\) is rational, the image of \(C\) is a curve. If it is a cell line, \(d=1\) and it contains two, three or four triple points, so all claimed bounds apply. Otherwise let \(D\) be the strict transform of \(\pi^*\Gamma\) on \(Y\). The cover is generically étale over \(\Gamma\), so this is reduced. The sign group is transitive on its components, which are the conjugates of \(C\) and have geometric genus one. Write \(D_Z=(\pi\circ\psi_Z)^*\Gamma\) for the reduced divisor on \(Z\) and \(D'=\phi^*D\) for its reduced strict transform on \(Z'\).

Let \(m_P=\operatorname{mult}_P\Gamma\), \(S_2=\sum_P m_P^2\), and \(n_x=D\cdot E_x\). In the resolution chart above, \((u,v)=(z_a^2,z_c^2)\) are pullbacks of two plane coordinates centred at \(P\). They equal \(A^2(1+t^2)^2/4\) and \(-A^2(1-t^2)^2/4\). The ratio of their leading coefficients is nonconstant as a function of \(t\). Consequently the nonzero homogeneous initial form of a local equation of \(\Gamma\) has valuation exactly \(2m_P\) after substitution. This computes the entire exceptional coefficient, including tangent branches and all multiplicities. Intersecting the total transform with \(E_x\) then gives \(n_x=4m_P\), since \(E_x^2=-2\). On \(Z'\) the projection formula gives \(D'\cdot e_x=n_x\), the multiplicity of \(D_Z\) at the blow-up centre. Hence \(N_1=\sum_x n_x=128S_1\) and \(N_2=\sum_x n_x^2=512S_2\).

On the normalization of each component of \(D\), the normalized pullback from \(Z'\) has degree two, or splits into two degree-one components. Ramification occurs at precisely the points where the pulled-back branch divisor \(\sum E_x\) has odd order. This follows by restricting the local equation of the double cover to a uniformizer on the normalized curve. A point of positive order contributes at least one to \(D\cdot\sum E_x\). Thus the number \(r\) of ramification points is at most \(N_1\), and Riemann–Hurwitz gives \(h(D_Z)=h(D')=r/2\), including the split cases.

| Surface and divisor | Self-intersection | Canonical intersection | \(h\) |
|---|---:|---:|---:|
| \(Y,\ D\) | \(256d^2-N_2/2\) | \(384d\) | \(0\) |
| \(Z,\ D_Z\) | \(512d^2\) | \(768d\) | \(r/2\) |
| \(Z',\ D'\) | \(512d^2-N_2\) | \(768d+N_1\) | \(r/2\) |

Indeed the pullbacks of the plane class square to \(256\) or \(512\) by the two finite mapping degrees. On \(Y\), subtract \(\sum_x(n_x/2)E_x\) from the total transform and use crepancy. On \(Z'\), subtract \(\sum_x n_xe_x\) from the total transform and use \(K_{Z'}=\sigma^*K_Z+\sum_x e_x\), where \(\sigma:Z'\to Z\) is the blow-up.

## Exact optimization

Bézout on the nine cell lines gives \(3S_1\le9d\), and \(S_2\ge S_1^2/8\) by Cauchy–Schwarz. The derivative of \(M_X(\alpha)\) with respect to \(h\) is \(3\alpha(2-\alpha)\ge0\). Increasing \(S_2\) decreases the form on \(Y\) and \(Z'\), while the form on \(Z\) is independent of it. Hence \(r=N_1\) and \(S_2=S_1^2/8\) jointly give necessary tests. Dividing \(M_Y,M_Z,M_{Z'}\) by \(256,512,512\) respectively gives, at \(r=N_1\),
\[
\begin{aligned}
F_Y&=\tfrac{27}4-3\alpha d+\alpha^2(\tfrac12d^2+\tfrac94d-\tfrac12S_2),\\
F_Z&=\tfrac94-3\alpha d+\tfrac34\alpha S_1+\alpha^2(\tfrac12d^2+\tfrac94d-\tfrac38 S_1),\\
F_{Z'}&=\tfrac{17}4-3\alpha d+\tfrac14\alpha S_1+\alpha^2(\tfrac12d^2+\tfrac94d-\tfrac12S_2).
\end{aligned}
\]
The three divided forms agree with the source. For the finite scan set \(S_2=S_1^2/8\) and multiply each by \(32\) to obtain integer coefficients \(a,b,c\). Here \(b<0<c\). If \(2a\le-b\), test \(a+b+c\ge0\) at the right endpoint. Otherwise test \(4ac\ge b^2\) at the interior minimum. Over \(1\le d\le153\), \(0\le S_1\le3d\) integral, the only survivors with \(d\ge150\) are \((150,171),(151,172),(152,173)\). The table in the statement is the largest surviving \(d\) for each displayed \(S_1\).

For every \(d\ge154\), set \(s=S_1/d\in[0,3]\), \(S_2=S_1^2/8\), and \(\alpha=c/d\). The resulting functions from \(F_Z,F_{Z'}\) are
\[
\begin{aligned}
G_Z&=\tfrac94-3c+\tfrac34cs+c^2\bigl(\tfrac12+(\tfrac94-\tfrac38s)/d\bigr),\\
G_{Z'}&=\tfrac{17}4-3c+\tfrac14cs+c^2\bigl(\tfrac12-\tfrac1{16}s^2+\tfrac9{4d}\bigr).
\end{aligned}
\]
Both decrease with \(d\) at fixed \(c,s\). On \(0\le s\le91/80\), use \(G_Z\) and \(c=21/10\). It increases in \(s\), and its maximum at \(d=154,\ s=91/80\) is \(-1719/1408000\). On \(91/80\le s\le3\), use \(G_{Z'}\) and \(c=25/8\). It decreases in \(s\) there, and its maximum at the same endpoint is \(-11581/20185088\). Both choices have \(0<\alpha\le1\). This excludes every \(d\ge154\), independently of the source's three-interval certificate.

## Defects and corrections

1. **The square root is meromorphic in G1B_NOTE §2(b).** At a node with \(b_P=00\), consider the local component \(B=W=0\) of the centre-root divisor. The progression \(P\) contributes \(A\), generically nonzero there. Only the other three progressions with midpoint \(00\) can vanish generically there, to order \(2\) each. The denominator has order \(8\), so \(F\) has a pole of order at least \(2\) along that component. Use meromorphic \(H\) and \(\sqrt F\), then normalize the extension by \(p\) as above. [G1B_NOTE.md, §2(b)](https://github.com/drew2apps/magic-square-of-squares-lean/blob/0f3cc52ce8ebd739d6725d75904b8b6d2a2814a5/experiments/genus1_bound/G1B_NOTE.md#L67)
2. **The printed multiplicity estimate needs the exceptional simple normal crossing condition and a square.** In Miyaoka's Lemma 3.3, \(\epsilon_j\) is the number of exceptional components at the blow-up centre minus one, by the total-transform formula on p. 413. Since the exceptional divisor is simple normal crossing at every step, \(\epsilon_j\in\{0,1\}\). This justifies multiplying \(1-\epsilon_j\le\alpha m_j\) by \(1-\epsilon_j\) in the printed estimate. In the first displayed estimate of Proposition 3.5 the term \(\alpha^2m_i\) should read \(\alpha^2m_i^2\), as in Proposition 3.2 and the subsequent calculation. These corrections preserve (i) and the use of Remark G. [Miyaoka 2008, pp. 413–415](https://www.kurims.kyoto-u.ac.jp/~prims/pdf/44-2/44-2-15.pdf)
3. **The continuous certificate starts at \(154\).** The g1_degree_bound.py overview and the comment above Part E say \(153\), while the code and G1B_NOTE use the correct \(154\). At \(d=153,\ S_1=348249/2000,\ S_2=S_1^2/8\), all three relaxed quadratics have strictly positive minima. The integer scan at \(153\) handles this degree. [g1_degree_bound.py](https://github.com/drew2apps/magic-square-of-squares-lean/blob/0f3cc52ce8ebd739d6725d75904b8b6d2a2814a5/experiments/genus1_bound/g1_degree_bound.py#L164)

## Uncertain concerns

None affecting the stated bound. The surviving \((152,173)\) is a feasible pair for the relaxed numerical inequalities. Geometric realization of such a pair is a separate question.

## Optional suggestions

- Quote the degree bound with the explicit dependency on Theorem 1.3(i) and Remark G. State the branch-line case separately and describe ramification by parity of intersection with the exceptional divisor on the normalized curve.
- Credit the prior finiteness theorem of Bruin, Thomas and Várilly-Alvarado, Theorem 1.5. The contribution examined here is an explicit degree cap for genus one. [Bruin–Thomas–Várilly-Alvarado](https://arxiv.org/abs/1912.08908)

## Reproduction and statements for Lean

Run from the repository root with Python's standard library.

~~~sh
python3 -I reviews/genus-one-degree-bound/check_bound.py
~~~

The deterministic script takes under one second. It reproduces the arrangement's Euler calculation, the integer scan, the exact counterexample to the stale continuous cutoff, and the rational tail certificate. The local divisor and resolution computations are derived above in explicit charts. The upstream copy of the note matched tag v0.8.3. Its g1b_note_check.py reported ALL CHECKS PASS after checking the exact certificate, quarter-integer scan, and controls. Its g1_degree_bound.py reported OK with the same bound and table using PYTHONHASHSEED=2. The two runs took about 74 s and 12 s, respectively, after acquiring a compute slot. The results for the nine-square surface also agree with literature/miyaoka_bound.py. [Source checker](https://github.com/drew2apps/magic-square-of-squares-lean/blob/0f3cc52ce8ebd739d6725d75904b8b6d2a2814a5/experiments/genus1_bound/g1b_note_check.py)

The finite line arrangement, node chart identities, integer quadratic sign test, rational certificate and degree table are suitable for Lean. The local normalization, intersection and genus formulas, and Miyaoka's inequality with Remark G are named geometric inputs for a formal arithmetic theorem. The script's arithmetic checks have status computer algebra / numerics only.

## Next

1. Incorporate the corrected local square-root statement and the scope in the project's degree-bound citation.
2. Use the necessary inequalities indexed by \(S_1\) when restricting the plane configurations in a classification.
