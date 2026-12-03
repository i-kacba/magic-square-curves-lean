# Referee report on the seven-line quotient fibrations, PART3

Theorem 17 holds for the **Jacobians**. In case 4 the genus-one fibration has no real section. Its Jacobian generator \(R_D\) exists over \(\mathbf Q(w)\), and its inverse image does not give a section over that field. Corollary 18 holds in all five cases. Exact reductions at small primes replace both height determinants used to exclude Bremner's point from sections and the two rank-one bisection families.

The subject is [PART3](../../surfaces/quotients/PART3.md) at `c1f8098`. The earlier inputs are the six-line Picard numbers and the quotient classification. [Picard review](../picard-k3/REPORT.md) · [Quotient review](../quotients/REPORT.md)

| Claim | Verdict | Scope |
|---|---|---|
| 1. Theorem 17 | Confirmed with stated caveats | All five rational Jacobian groups, geometric ranks and the indicated constant twists. The interpretation of \(R_D\) as the image of a rational section fails in case 4. |
| 2. Corollary 18 | Confirmed | Exact independence in all five cases. Map the hypothetical section to the Jacobian before taking the trace. |
| 3. Section lifts | Error in case 4, confirmed with stated caveats for the bounded tests in the other cases | The tested case-4 curves are images in the cubic model. A conclusion for all multiples is unsupported. |
| 4. Bisections | Confirmed with stated caveats | Restricted list of 94 twists, ten rank-zero spot checks, both rank-one twists and exact fibre independence. Seven ranks and bisections outside the list remain undecided by this computation. |
| 5. Bidegrees | Confirmed | Independent check of 5,540,960 degree-two rational functions in each direction and the branch lower bound. |
| 6. Proposition 19 and erratum | Confirmed with stated caveats | All 19 normal forms, their Picard labels, inertia supports, and the 30 K3 plus 4 Enriques orbits. A third crossing needs its own inertia in the branch description. The corresponding square root is redundant in the function field. |

## 1. Theorem 17 and the case-4 torsor

**Status — written proof, independently refereed.** Write \(U=B_1A_2\), \(V=A_1B_2\) and \(A=A_1A_2\). The fibre model with \(q^2=T,\ r^2=A_1T+B_1,\ s^2=A_2T+B_2\) maps to \(E:y^2=x(x+U)(x+V)\) by \(x=AT,\ y=Aqrs\). The degree-four map is the quotient by the even sign changes of the three roots. Their three nonidentity elements act without fixed points on the smooth generic fibre, so they are translations by the three nonzero geometric 2-torsion points of the Jacobian. The induced map of Jacobians factors through multiplication by two and identifies the Jacobian of the fibre with \(E\). This argument applies to the genus-one torsor in case 4.

For each specialization I factored the integral root differences after clearing denominators by a square. The columns below are the square-free representatives of the evaluated primitive irreducible factors, together with \(-1\) and the constant prime factors. Sign and prime-valuation parities have full column rank. Thus every nonconstant square-free divisor in Gusić–Tadić's criterion has nonsquare specialization. The models have distinct roots at these parameters, full rational 2-torsion, and nonconstant \(j\). PARI's two rank bounds agree and the specialized torsion order is four in each row. [Gusić–Tadić, Theorem 1.1](https://arxiv.org/abs/1409.7189) · [Independent check](check_mw.sage)

| Case | \(w_1\) | Square-class columns | Rank bounds | \(w\) for full saturation |
|---|---:|---|---|---:|
| 1 | \(-10/3\) | \(-1,2,-39,-30,-21,82,173\) | \((1,1)\) | \(-10/3\) |
| 2 | \(-14\) | \(-1,2,-15,-13,-14,197,22,199\) | \((1,1)\) | \(-10/3\) |
| 3 | \(-10/3\) | \(-1,2,-39,-30,-21,73,109\) | \((1,1)\) | \(-10/3\) |
| 4 | \(-10/3\) | \(-1,2,-39,-30,-21,82,191\) | \((1,1)\) | \(-10/3\) |
| 5 | \(-17/3\) | \(-1,2,-69,-15,-42,-33,-51,262,271\) | \((1,1)\) | \(-15/2\) |

In each saturation fibre \(R_D\) has infinite order and index one modulo torsion. Divisibility modulo torsion in the generic group would give divisibility modulo torsion in the smooth specialized fibre. The resulting group is \(\mathbf Z R_D\oplus(\mathbf Z/2)^2\) in all five cases. The rank-bound fibre and the saturation fibre need not coincide.

Up to nonzero constants, the discriminant and \(c_4\) are \(U^2V^2(U-V)^2\) and \(U^2-UV+V^2\). Their coprimality detects multiplicative reduction at every finite discriminant zero. At infinity use the degree-two Weierstrass line bundle, so the orders are computed with degrees 24 and 8. The only positive order at infinity occurs in multiplicative reduction. The geometric bookkeeping is

| Cases | Fibres | Trivial lattice | Its rank | Picard numbers | MW ranks |
|---|---|---|---:|---|---|
| 1, 3, 4 | \(4I_4+4I_2\) | \(U_{\rm hyp}\oplus A_3(-1)^4\oplus A_1(-1)^4\) | 18 | \(19,19,20\) | \(1,1,2\) |
| 2, 5 | \(2I_4+8I_2\) | \(U_{\rm hyp}\oplus A_3(-1)^2\oplus A_1(-1)^8\) | 16 | \(18,18\) | \(2,2\) |

For the extra generators, the exact twist-point equation, infinite order, index one and specialized torsion order four pass in cases 2, 4 and 5. The constant twist by \(d\) contributes the \(\mathbf Q(\sqrt d)/\mathbf Q\) anti-invariant eigenspace. These are one-dimensional because \(R_D,H\) are independent and exhaust the geometric rank after tensoring with \(\mathbf Q\). This also excludes any other quadratic character in the geometric group tensored with \(\mathbf Q\). The integral index of the span remains unchecked.

In case 4, \(A_1=2(w^2-1)\), \(A_2=1\), and
\[
q^2=T,\quad r^2=w^2+2(w^2-1)T,\quad s^2=w^2-1+T.
\]
At the smooth fibre \(w=1/2\) the last two equations give \(T\le1/6\) and \(T\ge3/4\). On homogenizing, the points at infinity would have \(r^2=-3q^2/2\), forcing \(q=r=0\) and then \(s=0\). There is no real point of this projective fibre. A real section would give one by properness. On the plane line \(D=0\), \(T=w^2\), and the last two right-hand sides become \(w^2(2w^2-1)\) and \(2w^2-1\). Their square classes cancel in \(y^2\) on the cubic.

Away from the 2-torsion the square conditions for being an image are
\[
([x],[x+U],[x+V])=([A_1A_2],[A_2],[A_1]).
\]
There is a section over \(\mathbf Q(i)\). In the notation of Theorem 17, \(R_D+H+(-V,0)\) satisfies all three conditions. This gives a geometric section for Shioda–Tate and also shows that the case-4 coset over \(\mathbf Q(i)\) has a different representative from the one used in §1.3. In cases 1, 2, 3, 5 all three square conditions hold at \(T_D=1\). Their rational images are the odd multiples of \(R_D\) because multiplication by two kills the rational torsion.

## 2. Corollary 18

**Status — written proof, independently refereed.** Map a hypothetical section of the genus-one fibration through Bremner's point to \(E\). In a finite Galois closure \(L/\mathbf Q\), specialization at the smooth rational fibre commutes with the Galois action and addition. Each conjugate specializes to the same point \(R_0\). The trace belongs to \(E(\mathbf Q(w))\) and specializes to \([L:\mathbf Q]R_0\). Theorem 17 makes this equal to \(nR_D(w_0)\) modulo torsion. The exact certificates below exclude every such relation. The proof uses the rank of the invariant group, so it applies even when the group over \(L(w)\) has rank two. The signs of the fibre representatives only change signs of columns, and the other sign of \(w_0\) gives the same fibre equations.

Use \(\ell=3\). A good prime \(p\ne3\) with \(3\nmid\#E(\mathbf F_p)\) excludes rational 3-primary torsion. At primes with \(3\Vert\#E(\mathbf F_p)\), project by multiplying by \(\#E(\mathbf F_p)/3\) and take discrete logarithms in the order-three subgroup. Any dependence modulo torsion would give a primitive coefficient vector, hence one nonzero modulo three, in the kernel of all these rows. Here \(p:N:(\cdots)\) records the prime, group order and row for \((R_D(w_0), R_0)\).

| Cases | Prime excluding 3-torsion | Rows |
|---|---|---|
| 1, 3, 4 | \(47:40\) | \(11:12:(1,2)\), \(53:60:(0,1)\) |
| 2, 5 | \(41:52\) | \(19:24:(1,1)\), \(43:48:(1,2)\) |

## 3. Section lift tests

On the normalization, \(b\) is the cardinality of the union of the two odd supports, with geometric points at infinity included. The two forced places belong to the support of \(g_1\). For a degree-two component over a rational base the genus is \(b/2-1\). For a connected degree-four component it is \(b-3\). Thus \(b>4\) excludes a lift of geometric genus at most one.

**Status — computer algebra / numerics only (exact branch computation).** The rechecked pullback branch numbers are \(2,6,14,26\) in cases 1 and 3 and \(2,10,26,50\) in cases 2 and 5, in order of \(j=1,3,5,7\). The three root conditions hold on all these section images. In cases 2 and 5 the quadratic-field rows give \(6,18,14,26\) in order of \((|j|,|h|)=(1,2),(1,4),(3,2),(3,4)\), again with all three root conditions. [Independent check](check_mw.sage)

The stated range consists of \(jR_D\), \(j=1,3,5,7\), up to sign, and \(jR_D+hH\), \(j=-1,1,3\) and \(h=-4,-2,2,4\), in the rank-two cases. In case 4 the two missing square conditions persist on the tested coset, even over \(\mathbf Q(i)\). Its \(r^2,s^2\) classes agree with \([g_1]\), so the numeric test on the cubic image still gives the union of odd supports of the full pullback from that image. It gives \(2,6,14,26\) for \(jR_D\), and \(10,34,14,38\) for \((|j|,|h|)=(1,2),(1,4),(3,2),(3,4)\). These computations concern covers of the cubic image, and its intermediate cover by the genus-one model already adjoins \(\sqrt{g_1}\). In particular the \(b=2\) row in case 4 is a degenerate bisection of the genus-one model.

**Status of an all-multiples conclusion — open in this review.** Rank one makes the set of rational section images explicit in the four cases with a section. A proof for all odd integers needs control of the odd support of \(g_2\) beyond the tested multiples, including collisions, tangencies and the points already in the support of \(g_1\).

## 4. Bisections

**Status — computer algebra / numerics only (exact rank checks).** The recorded upper bounds split per case as \(15/0,\ 17/4,\ 13/2,\ 14/1,\ 26/2\) for ranks bounded above by zero or one. Rechecked the injectivity conditions for all 94 recorded fibres and independently recomputed PARI at two rank-zero rows per case and both rank-one twists. The two lower bounds come from the explicit nontorsion points with \(x=2(w^2-1)\) and \(x=-(w^2-1)(w^2-2)\) for \(\delta=2(w^2+1)\) and \(\delta=2-w^2\), respectively.

**Status — written proof, independently refereed (exclusion from both rank-one families).** On \(\mathbf Q(w)(\sqrt\delta)\) the invariant and anti-invariant rational spans give \(R_D\) and the displayed twist point \(P_\delta\). At the split fibre an occurrence of \(R_0\) would give a dependence modulo torsion of \((R_D(w_0),R_0,P_\delta(w_0))\), since this statement can be checked after clearing denominators. The following full-rank rows give a certificate by the same method as in §2. Either sheet over \(w_0\) just changes the sign in the last column.

| Case | Prime excluding 3-torsion | Rows |
|---|---|---|
| 2 | \(139:148\) | \(19:24:(1,1,1)\), \(43:48:(1,2,0)\), \(149:156:(1,2,2)\) |
| 5 | \(109:112\) | \(19:24:(1,1,2)\), \(43:48:(1,2,0)\), \(113:120:(1,0,2)\) |

A rational point of the bisection normalization over an unramified base value implies splitting there. The 94 twists considered are square classes built from at most two finite bad-fibre factors, scaled to split at \(w_0\). A general bisection can branch at good fibres, and incidence on a singular image must be distinguished from the existence of a rational place on its normalization. Also, a quadratic base of genus zero has two geometric branch points. The rank screen includes square-free products of degrees three and four with four branch points. On the two rank-one conics \(g_1\) becomes square, so the remaining cover is the double cover given by \(g_2\). The \(b\ge16\) claim is for the listed combinations with \(|2a+1|\le3\), \(1\le |b|\le3\).

**Status — computer algebra / numerics only (exact branch computation).** I checked both parametrized conics, the three square conditions for the indicated bisections, and the branch values \(16,32,64,80,144,160\) in each case. The genus of each double cover is at least seven. This computation covers the displayed representatives and coefficient bounds. [Independent check](check_mw.sage)

## 5. Bidegrees \((2,1)\) and \((1,2)\)

**Status — computer algebra / numerics only (exact).** An independent pass using gcds of the reductions counted 5,540,960 primitive coprime pairs of numerator and denominator polynomials in each direction, up to common sign. The maximum of their two degrees is exactly two and all coefficients lie in \([-7,7]\). Every curve passed the lower bound \(b\ge5\) using \(p=10007\) alone. The code uses squarefree gcd decomposition for difficult cases and the lower bound \(\deg F-2\deg\gcd(F,F')\) on the finite odd support for a quick pass. [Independent census](check_bidegrees.py)

The two numerators are binary forms of degree 12 with a common homogeneous square denominator. At a prime at which both numerator reductions are nonzero, reduce their zero divisors on the projective parameter line. The multiplicity at a special-fibre point is the sum of multiplicities of its reductions from the generic fibre, counted over algebraic closures. An odd multiplicity must have an odd contributor, so the union of the two odd supports can only shrink. This includes the place at infinity. If either polynomial reduces to zero, the code gives the trivial lower bound. Thus the original criterion, taking the minimum of two such bounds, is also valid.

Every integral curve of either bidegree on \(\mathbf P^1\times\mathbf P^1\) has arithmetic genus zero and projects isomorphically to one factor. There is no elliptic base curve of those bidegrees. The stated branch bound excludes genus zero and genus one among components of the lift of every graph in the box. It gives no census for \((2,2)\). For a smooth genus-one base curve, the condition for preservation of genus is an unramified cover.

## 6. Proposition 19 and the erratum

**Status — computer algebra / numerics only (exact catalogue).** The independent RREF enumeration gives \(3,5,3,2,3,1,1,1\) degree-four seven-line K3 quotients up to the respective arrangement stabilizers. The rank-three character spaces on `7b` give 30 K3 and 4 Enriques orbits. Each of the 30 K3 cases has two further crossing points with inertia loss. In degree four the inertia of the target has full rank except over Q4 crossings, as checked at every crossing. Above each Q4 crossing the quotient has four points. This refers to the morphism of normal surfaces. On resolved models one must account for exceptional divisors. [Independent orbits, square classes and inertia](check_catalogue.py)

I verified the six square classes in all 19 rows by evaluating the seven cells on the cross product and testing the indicated ratios modulo squares, on the chart where the pencil coordinates and square classes are defined. The six character words are a basis of the even subsets, and omitting the two linear conditions leaves a basis of \(W\). The unique size-six word in each \(W\) matches the claimed Picard label. The quotient correspondence for that character pulls back its K3 transcendental Hodge structure isomorphically onto the transcendental part of \(Y\): it contains all of \(H^{2,0}(Y)\) and the complementary rational Hodge structure is of type \((1,1)\), hence algebraic by Lefschetz. This justifies using the independently refereed six-line Picard numbers on the minimal K3 models. [Six-line Picard review](../picard-k3/REPORT.md)

When there are three Q4 crossings on \(M\), the third inertia element is the sum of the first two. If the third crossing is on \(M,c_1,c_2\), the additional pencil class represented by \(M+c_1\) is the sum of the classes represented by \(M+a_2\) and \(M+b_2\) modulo \(W\). Indeed, their difference is \(M+c_1+a_2+b_2\in W\). Thus \(g_3\) may describe the third crossing, while the extension still has just two independent generators.

## Reproduction

Run from the repository root with SageMath, SymPy and python-flint. The Sage invocation below preparses in memory, using the project's Sage Python launcher or `sage -python`. Add case numbers `1` through `5` to select cases, and omit `branches` to run the Mordell–Weil, independence and rank checks alone. The bidegree checks each take on the order of minutes and can be split by the final two arguments, a zero-based slice index and the total number of slices.

```sh
sage-python -c 'from sage.all import *; from sage.repl.preparse import preparse_file; from pathlib import Path; exec(preparse_file(Path("reviews/quotients-part3/check_mw.sage").read_text()))' branches
python -B reviews/quotients-part3/check_catalogue.py
python -B reviews/quotients-part3/check_bidegrees.py a 7 0 1
python -B reviews/quotients-part3/check_bidegrees.py b 7 0 1
```

## Statements for Lean

- The Gusić–Tadić columns and all modular independence matrices are finite parity and linear algebra checks. Specialization injectivity and the elliptic-curve torsion reduction criterion enter as named hypotheses.
- The trace identity is an abelian-group lemma for an equivariant homomorphism and a fixed specialization value.
- The normal-form polynomial identities, rank-four character bases and third inertia relation are finite exact identities.

## State for resumption

- **Defects to correct.** In §§1.1–1.3 require all three Kummer conditions. Distinguish the case-4 Jacobian \(R_D\) from a section and replace the case-4 section rows by their actual interpretation. Limit the lift exclusion to the tested curves, and the bisection rank screen to the specified twists and normalization hypotheses. In Proposition 19 record the third inertia without introducing an independent field generator.
- **Unresolved scope.** No all-multiples branch exclusion or integral geometric Mordell–Weil basis was checked. The seven twist ranks bounded by one, twists outside the finite bad-factor family, and other pencil directions remain beyond these checks. Among the 85 rank-zero claims I reran ten PARI bounds and checked the specialization hypotheses for all 85. The \((2,2)\) census and the hexagon identities were outside the review.
- **Certificate to incorporate.** Replace the height determinants in §1.4 and §2 with the exact reduction certificates in this report.
- **Next computation.** If the section work resumes, first enumerate the actual case-4 descent coset over \(\mathbf Q(i)\), including possible halves, and test that coset with the three square conditions. For the bisections, the seven specific unresolved twist parameters are listed in PART3 §2. The commands above rerun the verified batches.
