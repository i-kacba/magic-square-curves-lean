# Independent referee report: Campana fibrations on the nine-square surface and its cover

Referee report on [REPORT.md](REPORT.md) (first version) by an AI agent of another model family, with its own code in
[referee/](referee/). Prepared for publication with edits of form only: links made repository-relative, the internal
name of the report replaced by "the report", archive file names replaced by their names in this folder. The verdicts,
statements and numbers are unchanged. Section numbers such as §3(f) refer to that first version; the repairs it asks
for are applied in the current REPORT.md (the plane-orbifold repair is its §3(d), the cover coverage its §7).

1. **Reduction — CONFIRMED WITH REPAIRS.** Degrees 4 and 6 suffice. The plane orbifold uses the reflexive calculation, and Orbifold Mordell gives finiteness of the image.
2. **\(W\), \((W,E)\) and the plane orbifold — CONFIRMED.** Independent exact finite-field certificates at 65521 reproduce all quartic ranks and all 58 sextic clique verdicts. The no-go lifts to characteristic zero.
3. **Cover \(X\) — CONFIRMED WITH REPAIRS.** Degrees 3 and 4 leave \((2,3,k\ge7)\). The archived sextic argument closes eight active index-two characters.
4. **Literature wording — NOT CONFIRMED as written.** The cited work supplies a specific Orbifold Mordell fibration mechanism. Its exclusion on the stated models gives no general implication about number-field abc.

## 1. Reduction and literature

**Base and signature.** Work geometrically in characteristic zero with a smooth proper curve
as base. Resolve any pencil first. The irregularities of \(W\) and \(X\) vanish by the complete
intersection and rational double points for \(W\), and by the cited simple connectivity for \(X\).
The plane also has irregularity zero. Blowups preserve irregularity. A regular 1-form on a
positive-genus base would pull back to a nonzero regular 1-form, and its fourth and sixth
powers would already give the required tensors. The log-residue argument for \(E\)
is valid by negative definiteness and is unnecessary here. Every fibre intersects the pullback of
a hyperplane from the original surface positively, as a general fibre does. Components over points
have zero such intersection. Dropping components in the total transform of \(E\) creates no punctures.

On \(\mathbb P^1\) a section exists in degree \(m\) precisely when
\(\sum_i\lfloor m(1-1/m_i)\rfloor\ge2m\). Campana's five minimal signatures
(*Fibres multiples*, Conj. 4.5) give the table. Increasing weights or adding marks only helps.

| Minimal signature | Witness floor sums | Usable test |
|---|---|---|
| \((2,3,7)\) | \(3+4+5=12\) at \(m=6\) | 6 |
| \((2,4,5)\) | \(2+3+3=8\) at \(m=4\) | 4 |
| \((3,3,4)\) | \(2+2+2=6\) at \(m=3\) and \(4+4+4=12\) at \(m=6\) | 3 or 6 |
| \((2,2,2,3)\), \((2,2,2,2,2)\) | at least 4 at \(m=2\), at least 8 at \(m=4\) | 4 |

For a triple, the sorted reciprocal sum must be below 1. With smallest weight 2, the second is
at least 3. If it is 3 the last is at least 7. If it is 4 the last is at least 5. With all
weights at least 3 one needs at least \((3,3,4)\). With four marks some weight must exceed 2.
The report's “6 only below 12” applies to the minimal \((2,3,7)\). For example \((2,3,8)\) also has
degree 8 since \(4+5+7=16\). Tests at 3 and 4 cover all GT signatures other than \((2,3,k\ge7)\).

**Differential.** For a vertical prime with multiplicity \(a\), write \(u\circ f=t^a v\) with \(v\)
a unit. A base section locally \(b(u)u^{-k}(du)^m\), with \(k=\lfloor m(1-1/m_i)\rfloor\),
pulls back with a factor \(t^{m(a-1)-ka}\). Its exponent is at least \(m(a/m_i-1)\ge0\).
The remaining tensor is a regular scalar times \((av\,dt+t\,dv)^m\). Codimension-one regularity
extends the section over the smooth surface, and across the nodes in the reflexive sense. The
pullback is nonzero generically. The pure-power cone is closed and includes zero, giving rank
at most one on the smooth locus. Use Campana (2004), §1.2 and §1.6 for the multiplicities and
§2.3 for the saturated sheaf viewpoint. the report's “Thm 5.12.1” citation does not support this step.

**Three source models.** For \(W\), count all components on the resolved pencil and descend
across any extra blowups. For \((W,E)\), take the minimum over components outside the total
transform of \(E\) and apply the check on \(W\setminus E=V^{\rm reg}\). Outside the fixed bad
primes, reducing to a node would make all three roots of one of the eight progressions vanish.
Primitive progressions prevent this. For the plane orbifold, a component \(D\) of multiplicity
\(a\) contributes \(a\,m(D)\), with \(m(D)=2\) on a cell line and 1 elsewhere (Campana, Def. 1.26).
The ramification index over the generic point of \(D\) is exactly \(m(D)\). Pull back directly to
\(V^{\rm reg}\), where the tensor test applies regardless of connectedness of the composite's fibres.

The report's §3(f) appeal to the regular table on \(W\) needs replacement by the reflexive certificate.
On the local node \(\mathbb A^2_{u,v}/\{\pm1\}\), \(f=u^2\) has multiplicity 2 on the image of
\(u=0\). The pullback \(f^{-2}(df)^4=16(du)^4\) is reflexive. On the resolution chart
\(q=u^2,\ s=v/u\) it becomes \(q^{-2}(dq)^4\), with a pole on \(q=0\). On smooth \(X\),
forms pulled back from \(V^{\rm reg}\) extend through the finite set above the nodes.

**Arithmetic.** Spread out the resolved morphism, divisors and boundary over a fixed ring of
\(S\)-integers. A section meeting a marked fibre outside the boundary has intersection
multiplicity \(\sum a_j I_v(y,F_j)\), either zero or at least the minimum. Enlarge \(S\) for bad
reduction. Points mapping exactly to a mark already lie over finitely many values. Smeets's
Thm 5.3 proves finiteness of the remaining image assuming number-field abc. Campana's Prop. 4.3
gives the projection and his Cor. 4.7 uses Faltings on smooth fibres of a general-type surface.
Singular fibre components still require their own analysis for finiteness of boards. KPS
Def. 11.1 and Lem. 11.4 use the same minimum, and Thm 1.4 gives a finite nonempty image over a
positive-characteristic global function field. BCJW Thm 1.5 and §5 use the number-field
implication for non-density on their threefolds. The papers supply precedents for this mechanism.
[Campana 2004](https://arxiv.org/abs/math/0110051) · [Campana 2005](https://arxiv.org/abs/math/0410469) ·
[Smeets 2017](https://arxiv.org/abs/1409.6706) · [KPS](https://arxiv.org/abs/1905.02795) ·
[BCJW](https://arxiv.org/abs/2410.06643) · [Javanpeykar §1](https://arxiv.org/abs/2611.27727)

## 2. Independent certificates on the nine-line surface

[verify.py](referee/verify.py) builds numerator lattices from the nine cell forms, imposes
branch-line and exceptional divisorial jets and computes all characters via grid symmetries.
It evaluates polarized Hankel minors of binomial-normalized binary coefficients at 80 plane
points. The partition uses \(z^Tz^{T'}=z^{T\triangle T'}\prod_{c\in T\cap T'}\ell_c\).
Controls are the normalized powers of \(2\,da+5\,db\), a perturbed last coefficient, and
the known one-dimensional regular quartic. It calls no author code.

| Degree | Reflexive upper space | Regular upper space | Nontrivial blocks | Trivial block |
|---|---|---|---|---|
| 4 | 16 in 11 characters | 1, with a nonzero Hankel minor | 49 blocks, rank 105/105 | 25/31, all 11 single-character tests full |
| 6 | 226 in 95 characters | 0 | 255 blocks, rank 25078/25119, 36 deficient | 444/532, all 95 single-character tests full |

The trivial block alone has false positives. For the three cells \(P,M,Q\) of a grid line,
set \(\omega=(z_P+\sqrt{-2}z_M+z_Q)\tau\). The three \(z_c\tau\) have distinct sign characters.
The trivial-character coefficient of each minor contains the factor
\(\ell_P-2\ell_M+\ell_Q=0\). The tensor is a nonzero scalar times \(\tau\) generically and fails
the full test. For sextics the touched pairs are exactly the pairs with a possible nonzero
coordinate in a block kernel. A nonzero rank-one tensor's support must be a clique. I found
130 touched pairs and the same 58 maximal cliques as the archive. All 58 homogeneous systems
have dimension zero, including both size-five, 30-variable systems (masks \((0,17,68,257,272)\)
and \((0,20,68,80,257)\), 459 quadrics apiece). Bit \(3(i+1)+(j+1)\) names cell \((i,j)\).
[Quartic and cubic results](referee/verify_m4_m3.txt) · [Sextic results](referee/verify_m6.txt) · [Sextic systems](referee/cliques6.sing)

**Lifting.** Use the standard-monomial coefficient lattice over a valuation ring above \(p\)
in a number field containing the hypothetical tensor. Scale the numerator vector to be integral
with a unit coordinate. Its reduction has a nonzero vector in the modular kernels of the
necessary integral jet equations. The evaluated, character-separated minors also reduce,
with units in the denominators and with the covering characters distinct. The independent
computation takes every parity-appropriate character. Homogeneity and affine dimension zero
exclude a nonzero solution over \(\overline{\mathbb F}_p\), since that solution would generate
an affine line in the zero locus. One good prime suffices, including in degree 6. Positive modular
nullities by themselves give upper bounds in characteristic zero.
[Referee report on the differentials engine](../../reviews/differentials/REPORT.md)

## 3. The 128-fold cover

**Twisted spaces and RR.** On \(V^{\rm reg}\), multiplication by \(\sqrt{f_S}\) identifies a
\(\chi_S\)-eigentensor with a tensor of twist \(|S|h/2\) vanishing on \(\sum_{L\in S}D_L\),
including multiplicities. This follows from \(\operatorname{div}(f_L)=2D_L\) and étaleness.
Codimension two on \(X\) adds no constraint. The archived constraints split by sign patterns
over the coincidence lines and use transverse jets for parallel triples with shared components.
The degree-3/4/6 archives cover all 33 orbits and 127 nontrivial characters, using the archived result files for the six- and eight-line sextic rows (now merged into
[data/twist_m6_j0_p524287.json](data/twist_m6_j0_p524287.json)). The respective upper
sums are 0, 112 and 2600. Positive sextic bounds (54 characters) give no lower bounds.
In particular, 56 versus 8 is a modular comparison and does not by itself prove a
characteristic-zero non-\(\tau\)-multiple sextic.

At the \(32|S|\) nodes with negative inertia on \(L_S\), the local trace \((-1)^m(m+1)\) changes
sign. The isolated fixed-point correction includes the order-two averaging and denominator 4,
giving the difference \(-8|S|(-1)^m(m+1)\). At \((m,J)=(1,6)\), untwisted \(\chi=2016\).
The archived JSON records four of the five stated pairs and the three four-line controls.
The all-eight-line log records 2144. The fifth pair \((1,4)\) has no archived RR row I could
locate. I independently got ambient 2848, rank 800 and kernel 2048 at 65521 using both coincidence
axes, as predicted. This is a sample of the twisted solver. [Archive audit](referee/audit_records.py) ·
[RR control code](referee/rr_control.py) · [RR control result](referee/rr_control.txt)

**Degrees 3 and 4.** In degree 3, the archived twisted zero bounds and the independently replayed
reflexive bound give at most \(\langle\omega_3\rangle\). [../../nine/genus-one/REPORT.md](../../nine/genus-one/REPORT.md) §7.3 supplies the explicit form. The
independent Hankel test rules out a cube. In degree 4 all positive twisted bounds are 4, for the
28 two-line characters. There is an exact inclusion: for \(S=\{i,j\}\), the spin coordinates give
four sections \(u_i u_j,u_i v_j,v_i u_j,v_i v_j\) of \(h\) in \(\chi_S\). Divide by \(u_i u_j\) and
write \(t_l=v_l/u_l\). The functions \(1,t_i,t_j,t_it_j\) are independent. Flip one endpoint
root of line \(i\) outside line \(j\), changing \(t_i\) while fixing \(t_j\), then use nonconstancy
of \(t_j\). Multiplication by the explicit \(\tau\) of twist \(-h\) gives four independent twisted
quartics, and the upper bound gives equality.

At \((29983,6822)\) modulo 65521 the normalized numerator of \(\tau\) is
\((27489,64137,29269,64137,27489)\) in my basis, with catalecticant determinant 9154.
The integral \(\tau\) of ../../nine/genus-one/REPORT.md §7.1 is primitive at that prime and spans the one-dimensional modular upper
space. For a pure quartic, \(\omega-\sigma^*\omega\) has catalecticant zero because its
\(3\times3\) catalecticant matrix is a sum of two matrices of rank at most one. By the
twisted-space description the difference is pointwise a scalar times \(\tau\), so it vanishes.
The invariant quartic test then excludes \(\omega\).
[Explicit tensors](../../nine/genus-one/REPORT.md) ·
Spin model: `side-attack/detcover/RESULT.md` in the companion repository magic-square-of-squares.

**Sextic coverage.** For \((2,3,k\ge7)\), distinct weights force the stabiliser of the fibration
to fix the three marked base points individually, hence to act trivially on the base.
The sextic belongs to the characters trivial on the stabiliser. Index one is excluded by the
invariant certificate. Of 127 possible index-two characters, 73 have zero upper bound and eight
active ones are closed by the joint and single-block certificates for the orbits of \((0,1)\)
and \((1,6)\). I reviewed the reduction and read the joint Gröbner logs, without regenerating
the joint systems. The \((0,1)\) single-block logfile has no separate dimension result, but
its 209 archived equations include each of the 20 variable squares individually. I checked the
same for the 36 variables of the other closed block. The joint \((0,1)\) run's 183 sample
points suffice because the resulting necessary conditions already imply dimension zero.

Of the remaining 46 active characters, 12 have an interrupted joint solve (their pure-twisted
cases were closed), and 34 had no joint Gröbner run. The latter include 8 characters in the
other two-line orbits, 25 four-line characters and 1 six-line character. The linear stage also
leaves cross-block pure-twisted deficiencies for \((0,2)\) and \((1,4)\), omitted from the report's summary.
Index at least four has no general test in the archive. Absence of pure sextics would suffice
for the remaining signature, with no converse established. The twisted low-degree ranks and
large joint systems are archival evidence. I used the reported smoothness and simple connectivity
of the cover without redoing the fundamental-group calculation. [Coverage and single-block checks](referee/audit_records.py)

## Quotable statement

> Exact finite-field certificates, independently recomputed at 65521 and lifted to characteristic
> zero, exclude fibrations with a general-type orbifold curve base, using Campana’s
> inf-multiplicities, on the resolved nine-square surface, the pair with the exceptional
> divisor deleted, and the nine-line plane orbifold of weight two. On the smooth 128-fold cover, degrees three and four leave only
> \((2,3,k\ge7)\), for which the sextic exclusion is partial. These geometric results concern
> the fibration mechanism using abc via Orbifold Mordell. That mechanism gives finitely many
> fibres, whose board points would still require analysis.

The number-field control \((425,304,104)\) gives entries \(17,121,225,321,425,529,625,729,833\)
with roots in \(\mathbb Q(\sqrt{17},\sqrt{321})\). The no-go concerns fibrations and permits this board.
