# Third read of *The Picard Numbers of Magic Square Surfaces*

I read `papers/picard-numbers/main.tex` at commit `a585530`, SHA-256 `269bd809ee73f98eebe6f075b6726f4b0732dd442ee31daaab3685dc0bbba23e`. This targeted third referee read was made by an AI system of another model family than the one that wrote the paper, and was limited to the four passages changed after the second read. The abstract was checked separately for the requested qualification.

**All four revised passages are confirmed. The abstract should specify geometric irreducibility.**

## 1. Lemma 8.4(b)

**Confirmed.** Over the target chart with the coordinate indexed by \(c_1\) nonzero, the squaring map is \(u_c\mapsto u_c^2\) in affine coordinates, with the square-free monomials in the source coordinates as a free basis. The defining equations identify \(X_A\) with the scheme-theoretic pullback along \(\lambda\). Flatness survives restriction to \(C_{\overline{\mathbf Q}}\). By flat going-down, every minimal prime lies over the generic point of that integral curve. Localizing there identifies these primes with the factors of the generic fibre, a product of fields since every branch form is nonzero at the generic point and the characteristic is zero.

The Kummer sign subgroup is the annihilator of \(N(C)\). Indeed, using \(\ell_{c_1}\) as denominator identifies the even subsets with exponent vectors for the coordinate ratios, and changing to \(\ell_0\) leaves their square classes unchanged. The component action is therefore the quotient sign action by this annihilator, giving the \(N(C)^\vee\)-torsor. Comparing the restrictions of the rational functions \(Y_T\) on an origin component and its Galois conjugate gives the stated character of translation. Its common kernel fixes exactly the displayed field, which is also the field of the strict transform because the resolution is defined over \(\mathbf Q\).

## 2. Remark 8.8

**Confirmed.** The field description is fair as a description of the ambient field used in the source. Auel and Singer list the line-preimage divisors over \(\mathbf Q(i,\sqrt2,\sqrt3,\sqrt5)\), and their companion `ComputeLinePreimages.m` constructs equations over that field. Their posted list in `Comps.m` is itself used over \(\mathbf Q(i,\sqrt2,\sqrt3)\) in the companion Picard-rank script. The remark makes no minimal-field claim. Its conclusion applies Theorem 8.7(b) exactly to the geometrically integral strict transforms of negative square. (Auel–Singer, arXiv:2609.09351v1, §§4.1 and 5, especially p. 39 and reference [57].)

## 3. Spanning families and the conditional rank 424

**Confirmed.** In Theorem 3.6 the map on divisor classes is \(q^*r_*\psi^*\). For a split plane curve \(C\), pulling back \(C^+-C^-\) along \(\psi\) adds only exceptional components mapping to points of the plane. Pushing forward along \(r\) drops contracted curves. The surviving divisors on \(Y_T\) are \(\mathbf Q\)-Cartier since its singularities are \(A_1\). Their pullbacks along the finite map \(q\) retain support over their images in the plane. The resulting support lies among the components dominating \(C\) and the node curves, which are the only curves of the resolution mapping to points of the plane. This also covers a split line for \(B_T\) that is a branch line for the full cover, with the applicable pullback multiplicities.

Proposition 8.1(d) and Theorems 5.1 and 6.1 supply all intrinsic anti-invariant algebraic generators used in Theorem 8.7. The remaining \(N_T\) are spanned by the node combinations of Lemma 3.2, and Proposition 8.1(a) supplies the trivial sign summand from node sums and the pullback of a line. One line avoiding the triple points gives that class as a weighted sum of its lifts. The Introduction's shorter list also suffices because the full pullback of any listed split curve is its degree times the line class, with support among its lifts and the node curves. The Introduction and §11 both keep the dimension \(424\) and the missing two dimensions conditional on the assumptions of §9.5.

## 4. Provenance and README

**Confirmed against the two reports.** The first read lists fourteen corrections, confirms Theorems A–D and requires the dominating-component hypothesis in E(iv). The second checks E(v), independently reproduces Table 11, verifies the outside reader's two lemma corrections and lists four further corrections. E(v) is new as a theorem in the draft. The earlier report and the first read already had the indicated character or rank calculations. Section 10 and the README give consistent accounts, cite both AI reads and explicitly state the absence of human refereeing. The README qualifies negative-square curves by geometric irreducibility. The public tag `picard-preprint-draft-1` serves the same TeX source as the reviewed commit. [First read](REPORT.md) · [Second read](SECOND-READ.md)

## Abstract

Insert “geometrically irreducible”: on the nine-square resolution, take the pullback of a plane line \(L\) that avoids the triple points and is not defined over \(K=\mathbf Q(\zeta_{24})\), and unite it with the \(256\) node curves. The reduced pullback has square \(256\) and is disjoint from the node curves, so the union has square \(256-2\cdot256<0\), while descent of the union would force descent of its unique one-dimensional plane-image component \(L\).

## Corrections

1. **Abstract, line 94.** Replace `every curve of negative self-intersection` with `every geometrically irreducible curve of negative self-intersection`.

**Verdict: all four revised passages stand. The draft is ready after the abstract qualification.**
