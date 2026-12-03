# Referee report on low-degree seven- and eight-square lifts

| Claim | Verdict | What may be cited |
|---|---|---|
| (1) C1 and C2 | **C1 and C2(a), (c) confirmed. C2(b) has an error at special points.** · `written proof, independently refereed` after the correction | On a geometrically integral plane curve avoiding the kept cell lines as components, \(r\) is the geometric function-field square-class rank. On a curve defined over \(\mathbf Q\), every geometric component has field exactly \(\mathbf Q(\sqrt{\kappa_n}:n\in N)\). A nonsquare \(\kappa_n\) excludes a rational lift over every smooth point where all kept entries are nonzero. Use the same open set for the basis-evaluation criterion of C2(b). |
| (2) Theorem L | **Confirmed in its stated scope.** · `written proof, independently refereed` | Away from lines in the kept arrangement, the 56, 8 and 1 orbits for seven, eight and nine cells are complete. Every nondegenerate line in those lists has a nonsquare obstruction. The 263 six-cell records cover lines through two arrangement crossings only. |
| (3) Theorem K | **Confirmed with a field caveat.** · `written proof, independently refereed` in the sampled computational scope described below | The 89 \(\mathbf Q\)-defined smooth conics in 17 orbits give 35 and 3 lift-pair orbits for seven and eight cells. Every one of these 38 pairs has nontrivial \(\kappa\). The 118 quadratic-field conics give another 13 and 1 pair orbits up to symmetry and conjugation, and no pair occurs for nine cells. Relative \(\kappa\) over the quadratic field can be trivial. |
| (4) Theorem Q and cubic parity | **Confirmed with a clarification in Q1.** · `written proof, independently refereed` | There is one plane quartic of geometric genus one with \(B=0\) for seven cells, up to simultaneous board symmetry, and none for eight. Its two cusps are on the degenerate line \(S=0\), and its component field is exactly \(\mathbf Q(\sqrt2,\sqrt3)\). An integral cubic with genus-one normalization always has \(B>0\). |
| (5) Finiteness | **Confirmed with the scope below.** · `written proof, independently refereed` | For each fixed seven- or eight-cell set, every line, every smooth conic, and every geometrically integral plane quartic of geometric genus one carries only finitely many nondegenerate rational boards up to common scaling. For all lifts in these cases with genus greater than one, this uses Faltings' theorem. |

The review uses commit `4cbfe7c327fd83339f9be4321b8e59689f8af9d0`. A board here is a projective value point with all nine entries nonzero and distinct and all the entries in the fixed set in a common rational square class. The field of a lift means the smallest field defining that geometric component as a subcurve of the root surface. [Census report](../../search/low-degree/REPORT.md) · [Square classes](../../search/low-degree/SQUARE-CLASSES.md)

## Defects

- **C2(b) needs the smooth open where the kept entries are units.** Its hypothesis “off the branch locus” includes even-order contact with a cell line. Write \((m:S:D)=(t^2:u^2:tu+3u^2)\), a smooth conic, and take \(c_0=(0,0)\), with the other six cells \((1,0),(-1,1),(0,1),(1,1),(-1,-1),(0,-1)\). After \(u=1\), their monic pullbacks have discriminants \(-4,-7,-11,-15,17,13\), respectively. They are distinct irreducible quadratics over \(\mathbf Q\), hence have pairwise disjoint simple geometric root sets. The six geometric ratio classes are independent, so the relation space is zero and \(\kappa\) is trivial. At \((0:1:3)\) the denominator cell meets with order two, the other six are units and the lift of the normalization is unramified. All six products with \(m\) vanish, but the remaining values include 1 and 2, which cannot have common rational square class. The stated test incorrectly passes this point. [C2(b)](../../search/low-degree/REPORT.md#2-the-genus-criterion)
- **Separate the two field statements in Theorem K.** The 38 \(\mathbf Q\)-defined pairs all have nontrivial \(\kappa\). Over the conic's own quadratic field the relative class group can be trivial, as it is for source records 164 over \(\mathbf Q(i)\) and 123 over \(\mathbf Q(\sqrt2)\), with indices starting at zero. It can also be nontrivial, as it is for record 96 over \(\mathbf Q(\sqrt{-3})\). A quadratic conic has no component defined over \(\mathbf Q\) because its plane image is already non-rational in that sense. A rational value point there lies in the intersection with its distinct conjugate, so there are at most four value points. The \(\mathbf Q\)-defined case gives zero nondegenerate rational points by C2(c). [Theorem K](../../search/low-degree/REPORT.md#4-conics-theorem-k) · [Independent arithmetic](check_conic_arithmetic.py)
- **Use the joint orbit key when merging the quadratic conic table.** The shipped code minimizes the matrix and the cell set independently. In general that identifies pairs related by different symmetries. On the 150 raw quadratic pairs in this census, a simultaneous matrix-and-cell key under one board symmetry and optional conjugation gives the same 13 and 1 orbits, with no collisions between the old scopes. Thus the reported counts survive this verification. [Current key](../../search/low-degree/conics_sage.py#L377) · [Joint comparison](compare_censuses.py)
- **The quartic field calculation needs a fourth constant.** The three pair relations exhibit the obstruction and prove that the component field contains \(\mathbf Q(\sqrt2,\sqrt3)\). The relation space has dimension four. The additional relation using one cell from each half-divisor class also has square class 2, as proved below, so the exact field in the square-class table is correct. [Recorded quartic tests](../../search/low-degree/quartic_q1_check.py) · [Fourth relation](check_quartic_field.py)

## Uncertain concerns

The nonsquare obstruction in C2(c) is sound with exactly the two stated types of exceptions. The report's broader phrases about cubics or the next open degree should retain the **geometric genus-one plane normalization** hypothesis. The exclusions in this review make no determination of singular rational cubics or rational quartics with low-genus lifts. [Theorem Q](../../search/low-degree/REPORT.md#5-plane-curves-of-geometric-genus-one-with-b--0-theorem-q)

## Optional suggestions

- State the function-field identity in C2 using \(\prod (l_c/l_{c_0})^{n_c}\). For an even subset this makes the homogeneous scale change a square and gives an equality of functions on the projective curve.
- Mention explicitly that the projection center in Q1 cannot be a cone vertex. The proof below also explains why the singleton among seven **selected** lines can belong to a two-line class of the complete even-line configuration.

## Mathematical audit

### C1, C2 and the boundary of the obstruction

On an affine chart with \(l_{c_0}\ne0\), the map has a free algebra with basis the square-free monomials in \(x_c/x_{c_0}\), since each defining equation is monic in its own root. Thus \(\pi\) is finite flat. This justifies that every component over an integral plane curve dominates it. The generic Kummer algebra has \(2^{k-1-r}\) field factors of degree \(2^r\). On the normalization at a geometric place, units are squares in the completed local field, so the inertia order is two precisely when some ratio has odd valuation. In the arrangement with at least four kept cells, all kept valuations cannot be odd at once, by absence of four concurrent cell lines. This identifies the branch support with the places where some kept cell has odd contact. Riemann–Hurwitz gives \(1+2^r(g_B-1)+2^{r-2}B\), including the unramified case \(r=0\). The map from the kernel of the mod-two divisor map to the Jacobian sends \(f\) with \(\operatorname{div}(f)=2D\) to \([D]\). It is injective over an algebraically closed field, since trivial \([D]\) leaves only a square times a constant. For a rational base it is therefore zero. On an elliptic base \(r\) can be positive at \(B=0\), as for \(\Phi\) where \(r=2\). The criterion \(g\le1\) is equivalent to \(g_B=0, B\le4\) or \(g_B=1,B=0\), independently of the unramified square classes. [C1 and C2](../../search/low-degree/REPORT.md#2-the-genus-criterion)

For a geometric multiplicative relation, an algebraic square root changes under Galois by a sign character. Over a geometrically integral \(\mathbf Q\)-curve the square root can therefore be written \(\sqrt{\kappa_n}\,h_n\) with \(h_n\in\mathbf Q(C)\). Products of these identities yield a homomorphism in square classes. The components form a torsor under the characters of the relation space, with Galois acting by addition of those sign characters. The stabilizer of each is the same kernel, giving exactly the field claimed. On the smooth open with all kept entries units the algebra is étale over a regular curve and hence normal. Its components are disjoint there, so a rational point belongs to a Galois-fixed component. Equivalently, the local functions \(h_n\) at such a point are units and specialization gives the same square-class obstruction. If \(\kappa\) is trivial, each kept ratio is a product of the basis ratios times a square of such a unit, so testing the basis there is sufficient.

Both exclusions from this open matter. Even **outside the ambient branch arrangement**, smoothness is needed in C2(b). For the cubic \((m+S)(S+3m)^2=mD^2\), keep the six cells with \(i=-1\) or \(i=0\), and also \((1,0)\), with \(c_0=(0,0)\). The normalization on \(m=1\) has \(S=t^2-1\), \(D=t(t^2+2)\). The five nonconstant ratios from the two complete rows are, up to sign, \(t^2-2\), \(t^3+2t\pm1\), \(t^3-t^2+2t+2\), and \(t^3+t^2+2t-2\). They are distinct irreducible polynomials over \(\mathbf Q\), by the rational root test, and give independent geometric classes. The additional ratio \(m+S=t^2\) is a square in the function field, so \(\kappa\) is trivial. At the node \((1:-3:0)\), all five basis values are 1 or 4, while the additional value is \(-2\). Thus the basis test passes and the fibre has no rational point.

The exceptions in C2(c) can also occur. The integral cubic \((m+S)S^2=2mD^2\) has \(\kappa=2\) on the \(m,m+S\) relation and a rational lift with all kept entries 1 at the node \((1:0:0)\). The two normalization branches there are conjugate. For the cell-zero case, the smooth conic \(m(m-S)=2D^2\) has nonsquare \(\kappa=2\) for the \(m,m-S\) relation, but \((1:1:0)\) has a rational lift after keeping the six cells with \(i=-1\) or \(i=0\), whose entries there are 0 or 1. The nonsquare obstruction can still apply at an individual boundary point if a relation specializes using only units. At any special point the original fibre test is to compare the square classes of all nonzero kept entries using a nonvanishing pivot.

### Theorem L

Each restriction to a line outside the kept arrangement is a linear form. The ratios generate the even subsets of the distinct intersection points and have rank \(B-1\). With at least seven kept cells and \(B\le4\), the partition into groups of size at most three has at least two groups of size at least two, so the line passes through two arrangement crossings and belongs to the finite census. A line in the kept arrangement is excluded from Theorem L and is degenerate for the board problem. With six cells a single triple crossing and three ordinary intersections give \(B=4\), so the analogous finite list cannot cover the one-crossing pencils. [Theorem L](../../search/low-degree/REPORT.md#3-lines-theorem-l)

I compared the non-branch records in the two published tables by a joint line-and-cell key. Branch count, rank, genus, number of components, the all-nine degeneracy flag and the subgroup generated by the relation constants agree for all 328 orbits. As a spot check, on \(S=2m\) with free cells \((1,-1),(1,1)\), the seven remaining forms vanish in the groups \(m=0\), \(D=m\) and \(D=-m\). At the common zero \(m=0\) their proportional factors include \(-m,m,3m\), giving the classes \(-1\) and 3. Thus \(B=3\), \(r=2\), the lift has 16 genus-zero components, and their field is \(\mathbf Q(i,\sqrt3)\). [Geometry census](../../surfaces/invariants/REPORT.md#7-curves-over-lines) · [Independent comparison](compare_censuses.py)

### Theorem K

With \(\rho\) secants there are \(2\rho\) incidence slots. A common point with \(\mu\) secants saves \(\mu-1\) slots, and \(\mu\le3\). A tangent at a crossing contributes zero to this odd-contact calculation, even when secants also pass through that point. With at most four branch points, there are at most four shared crossings. This gives the following possibilities beyond the case of at least five tangents.

- Three secants need either their common triple point or at least two crossings of a triangle of lines.
- Four secants need a triple point and two other crossings, or four double crossings. In the first case each other crossing involves the fourth line. In the second the degree-two incidence graph is a 4-cycle.
- Five secants need two triple and two double crossings. Three triple crossings already require at least six lines, since every two distinct triples have at most one line in common. The two triples use all five lines and share one. The two double crossings pair the remaining two lines of each triple by a matching.
- Six secants force four triple points, with the six distinct secants joining all pairs. In the dual grid this would give four three-point lines with six distinct intersections, hence one horizontal, one vertical and both diagonals. The diagonals meet at the centre, and either the horizontal or vertical through that centre gives three concurrent lines, or the two off-centre choices and a diagonal give a triple corner intersection. Seven secants exceed the incidence budget.

These are necessary patterns. A conic satisfying a pattern also meets the budget for a corresponding choice of cells. Even if an intended secant is tangent in a particular solution, this decreases the upper bound obtained by counting the union of the planned secant intersections. Passing from eight or nine cells to a seven-cell subset preserves the upper bound on the odd support. Over characteristic zero a geometrically integral conic is smooth. A pair of lines is analysed componentwise, and a double line has the same value locus as a line. [Lemma K1](../../search/low-degree/REPORT.md#4-conics-theorem-k)

The two original solvers enumerate 7,216 templates. The independent exact sample below covers all five-tangency templates and the other five incidence types, including a conjugate pair. For arithmetic I compute the branch masks from shared arrangement crossings and evaluate all even relations at a point obtained from a tangent and a chord. This independently reproduces all 38 rational constant subgroups. The 32 hourglass components have \(B=2\), \(r=1\) and field \(\mathbf Q(\sqrt3)\). They have embedding degree two since \(\pi^*\mathcal O(1)=\mathcal O(2)\). In the dissertation's parametrization, \(m=2(a^2+ab+b^2)/3\), \(S=a^2-m\) and \(D=(a+b)^2-m\), which gives \(4(S^2+SD+D^2)=3m^2\) identically. Thus that family dominates the same plane conic and the sign changes give its companion root conics. [Michaud-Rodgers comparison](../../literature/REPORT.md#e-the-eight-seven-cell-configurations-what-is-known-for-each) · [Prior tangent census](../../prior/squares/tangent-conics.md)

#### Independent exact pattern sample

On the dual grid there are eight triples. Exactly 22 pairs of these triples intersect, and a five-set cannot contain three triples because their union has at least six cells. Inclusion–exclusion therefore leaves \(\binom95-8\binom62+22=28\) five-sets in general position. In the coefficient order \(N_{00},N_{01},N_{02},N_{11},N_{12},N_{22}\), direct dual evaluation gives the following data.

| Dual representative | Determinant | Tangencies | Orbit size |
|---|---:|---:|---:|
| \((0,1,-2,-2,-2,4)\) | 12 | 5 | 8 |
| \((2,0,0,-2,-1,-2)\) | 6 | 6 | 2 |
| \((4,-1,0,-2,0,-4)\) | 36 | 5 | 4 |
| \((6,-1,-1,-4,-1,-4)\) | 96 | 5 | 4 |

For the first representative the two distinct diagonal step coefficients prevent a swap and the two nonzero centre-step coefficients prevent sign flips. The second permits swapping steps and simultaneous sign change. The third permits the sign change of \(D\) and the fourth permits swapping the steps. The four orbits are distinct by the zero patterns of the centre coefficient and centre-step coefficients. The 18 smooth dual conics give \(8+2\binom65+4+4=28\) distinct five-sets, since two distinct smooth conics cannot share five points. This independently establishes the imported count for type (i). [Imported representatives](../../prior/squares/tangent-conics.md#five-or-more-tangencies)

For the other types, I selected the following patterns and solved the prescribing equations in characteristic zero.

- **(ii)** Prescribe the four tangents \(m\pm S,m\pm D\) and passage through \((0:1:-1)\), the triple point for the centre and the two corners \((-1,-1),(1,1)\). The dual matrix is \(\operatorname{diag}(a,-a,-a)\) with off-diagonal step coefficient \(e\). Passage forces \(2a(e-a)=0\), making the determinant zero. There are no smooth solutions.
- **(iii), rational** Use the same tangents and require \((1:1:0),(1:0:1)\), crossings of the three cells \((-1,-1),(-1,1),(1,-1)\). The first equation is \(e^2=0\) in the same dual pencil. The unique smooth solution is the circle \(m^2=S^2+D^2\).
- **(iii), quadratic** Prescribe the four corner tangents and the points \((1:1:1),(1:-1:1)\) from the secants \((-1,0),(0,-1),(1,0)\). The dual matrix is diagonal, \(\operatorname{diag}(a,b,c)\), and \(a+b+c=ab+bc+ca=0\). Since \(a\ne0\) for smoothness, normalize to \(a=1\). Then \(b,c=(-1\pm\sqrt{-3})/2\), giving exactly the two conjugate diagonal members in the census.
- **(iv), \(3,2,2\)** Use the triple \(i=1\) and fourth secant \((-1,-1)\). Choose the crossings with its two corner cells, so the passage points are \((1:-1:0),(1:0:1),(0:1:-1)\). Prescribe \(m-S,m\pm D\) tangent. The dual matrix has rows \((a,b,0),(b,2b-a,e),(0,e,-a)\). Its adjugate evaluated at the three points gives \(-4ab-e^2\), \(-(e-b)^2\) and \(-2a^2+2ab-b^2+2ae\). All three vanish only at the zero matrix.
- **(iv), \(2,2,2,2\)** Take the four corner secants around the cycle and the three tangents \(m\pm S,m+D\). The passage points \((1:\pm1:0),(1:0:\pm1)\) give the primal pencil \(a(m^2-S^2-D^2)+2bSD\). On \(m+S=0\), tangency forces \(b=0\), giving exactly the circle.
- **(v)** Use the two triples \(i=-1,j=-1\), matching \((-1,0)\) with \((0,-1)\) and \((-1,1)\) with \((1,-1)\). The passage points are \((1:1:0),(1:0:1),(1:1:1),(0:1:1)\). Use \(m,m+D\) tangent. Write the primal form with diagonal \(a,b,c\) and off-diagonal \(d,e,f\) in row-major order. Incidence gives \(c=-a-b,d=c/2,e=b/2,f=a/2\). The two tangency discriminants become \((a+2b)^2\) and \((2a+b)^2+8b^2\). Their common zero is the zero matrix. There are no smooth solutions.

### Lemma Q1 and Theorem Q

For the normalization \(E\) of an integral quartic of geometric genus one, \(\nu^*\mathcal O(1)\) has degree four. Its complete linear system embeds \(E\) in \(\mathbf P^3\) as an intersection of two quadrics. The three original linear forms give a projection from an exterior point \(O\), with no base point on \(E\). In particular \(O\) cannot be the vertex of a cone in the pencil. Projection from such a vertex has degree two onto its base conic, whereas the plane morphism here is birational of degree four.

For each of the four half-hyperplane classes \(D\), choose a basis \(a,b\) of the sections of \(D\). The three independent sections \(a^2,ab,b^2\) of the hyperplane bundle are three of the ambient coordinates, and their relation is the rank-three cone \(X_0X_2-X_1^2=0\). Its rulings restrict to the fibres of the degree-two map \([a:b]\). A plane cutting \(2D'\) for \(D'\in|D|\) is tangent along that ruling, including when \(D'\) is nonreduced at a ramification point. The two degree-two fibres cut by a plane are the two intersections of its projected line with the base conic, with a repeated fibre in the tangent case. This also shows that distinct half-hyperplane classes give distinct cones. Planes through \(O\) give two distinct tangents when \(O\) is outside the cone and one when \(O\) lies on its smooth locus. The argument uses the intersection divisor on \(E\) throughout. It covers nodes, cusps, tacnodes and contacts supported at intersections of the cell lines.

Seven chosen lines force three full pairs and a singleton among the four classes. The singleton can be one of two available tangent planes, with its companion outside the chosen set. The system tests divisibility by the singleton line and covers this case. Completing the square at \(O\) produces \(w^2=Q\) and \((w+\mu)^2=cP\) from two distinct double classes. If \(\mu\) were zero, the plane image would lie on \(Q=cP\), a conic equation since the two line pairs are distinct. Eliminating \(w\) gives the plane quartic, and the contour of a pencil member is the discriminant \(G(\lambda)\). The two chosen cones fix \(0,\infty\), the third pair has \(\lambda\ne0,1,\infty\), and a singleton at a point of the pencil with \(O\) on its cone is represented by \(\lambda_2=1\) and the double contour \(\mu^2\). The remaining distinct pencil positions are finite in this parametrization. The 840 systems and the rotated control both reproduce the unique pair and the verified geometric quartic \(\Phi\). [Lemma Q1 and the systems](../../search/low-degree/REPORT.md#5-plane-curves-of-geometric-genus-one-with-b--0-theorem-q)

Put \(X=m^2-D^2\), \(u=mS\), \(v=S^2\). Writing \(\Phi=0\) in three ways gives

\[
(X+4u-3v)^2=8v(X-2u+v),\qquad
(X+4u-v)^2=12vX,\qquad
(X+4u+5v)^2=24v(X+2u+v).
\]

These give classes 2, 3 and 6 for the three same-row products. All four half-hyperplane classes occur among the kept cells, so the ratio classes generate \(E[2]\) and the geometric rank is two. The relation space has dimension four. For the fourth relation choose \((-1,0)\) and the three cells with \(j=-1\). With \(H=D^2+4(S-m)D-S^2+3m^2\), the polynomial identity is

\[
H^2-8(m-S)(m-S-D)(m-D)(m+S-D)=\Phi.
\]

It gives square class 2. The function-field calculation on \(m=1\) recovers the constant 2 with square root \(H/(4m^2)\). This relation is independent of the three pair relations because it contains the singleton. The exact field is \(\mathbf Q(\sqrt2,\sqrt3)\). [Fourth relation](check_quartic_field.py)

There is a direct parity check on \(\Phi\). Each same-row pair has an even product and its crossing is outside \(\Phi\), as seen by substituting \(D=0\), \(m/S=-1,0,1\). Each of the six restrictions is therefore even on the normalization. The fourth relation then gives even contact on the singleton. The omitted centre and side have squarefree restrictions \(S^4+14S^2D^2+D^4\) and \(4S^4+20S^2D^2+D^4\), respectively. Either addition gives \(B>0\). Finally \(B=0\) requires even degree of every pulled-back cell section. This excludes the cubic only when its normalization has genus one and the required lift has genus at most one. [Quartic function-field check](../../search/low-degree/quartic_q1_check.py)

### Exact finiteness statement

Fix \(A\) of size seven or eight and an integral plane curve of one of these shapes. A point of a curve outside \(\mathbf Q\) with rational coordinates lies on a distinct conjugate and there are at most the squared degree such points. On a \(\mathbf Q\)-defined curve, the smooth nondegenerate open has no points from a component of genus at most one by L, K or Q and C2(c). For \(\Phi\) its two singular points also lie on the repeated-entry line \(S=0\). Any component of higher genus is defined over some number field, where Faltings applies to its normalization. A finite set of exceptional points of a plane curve or of its lifts adds only finitely many board values. This proves the verdict's projective finiteness statement. In particular it applies as well to plane quartics of geometric genus one with \(B>0\), using C1 and Faltings. [C1, L, K and Q](../../search/low-degree/REPORT.md)

## Replay log

The source files were exported at the pinned revision into a fresh directory. Source programs that write JSON ran in the export. All computations were single-threaded, under niceness 19 with a per-job timeout and a 2 GB virtual-memory limit. Wall times include slot waits where noted.

| Replay | Wall seconds | Result |
|---|---:|---|
| `quartics_b0.py` and `quartics_b0.py --rotate`, Sage Python | 92.6, 24.6 | Both JSON outputs agree byte for byte with the pin. The first run includes an 84 s slot wait. |
| `quartic_q1_check.py`, Sage Python | 23.3 | Absolute irreducibility, geometric genus one, both singular points, all kept parities and the three recorded pair constants. |
| `lines_crosscheck.py` and `make_census.py`, Python | 1.8, 0.3 | All 328 records pass the source control. The merged census matches byte for byte. |
| `compare_censuses.py`, Python | 24.9 | Independent geometry-table comparison and joint quadratic orbit counts. Includes a 24 s slot wait. |
| `check_conic_arithmetic.py --all-quadratic`, Sage Python | 17.3 | All 38 rational pairs and the hourglass check. For the 148 raw quadratic seven-cell pairs, the relative \(\kappa\)-rank distribution is 32 of rank zero, 84 of rank one and 32 of rank two. Both raw eight-cell pairs have rank one. Every relative constant tested belongs to the subgroup generated by \(-1,2,3\) in the corresponding base field. |
| `check_quartic_field.py`, Sage Python | 42.5 | Finds and verifies the fourth relation with class 2. Includes an 18 s slot wait. |
| Independent conic pattern sample | Hand elimination | All 28 five-tangency patterns and the six specified patterns in the other incidence types, including the two quadratic conjugates. |

For the conic arithmetic replay, seed 7216 selects one example per quadratic field for printed detail, with zero-based source indices 43, 81, 96, 110, 123 and 164. The optional all-quadratic run checks the relative field subgroup on every raw record. This proves, in addition to the stated rational arithmetic comparison, that every component field in the quadratic conic data is a subfield of \(\mathbf Q(i,\sqrt2,\sqrt3)\).

The independent pattern sample uses the displayed eliminations. Two Sage pilots for that sample stopped on vector and substitution coercions in my script, after 248.0 and 234.7 s including 219 and 159 s of slot time. I ended the subsequent queued run after recording the complete hand sample. The 7,216-pattern solving claim relies on the two pinned source runs, the completeness audit and the independent sample above.

Use Bash for the commands below. Set `repo` to the source repository, `replay` to an existing scratch directory and `review` to the absolute path of this report's directory. `PYTHON` denotes the project Python and `SAGE_PYTHON` the executable that runs Sage's Python.

~~~sh
git -C "$repo" archive 4cbfe7c search/low-degree surfaces/invariants | tar -x -C "$replay"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 2000000
cd "$replay/search/low-degree" || exit
nice -n 19 timeout 480 "$SAGE_PYTHON" -B quartics_b0.py
nice -n 19 timeout 480 "$SAGE_PYTHON" -B quartics_b0.py --rotate
nice -n 19 timeout 240 "$SAGE_PYTHON" -B quartic_q1_check.py
nice -n 19 timeout 180 "$PYTHON" -B lines_crosscheck.py
nice -n 19 timeout 90 "$PYTHON" -B make_census.py
nice -n 19 timeout 90 "$PYTHON" -B "$review/compare_censuses.py" . ../../surfaces/invariants
nice -n 19 timeout 180 "$SAGE_PYTHON" -B "$review/check_conic_arithmetic.py" . --all-quadratic
nice -n 19 timeout 120 "$SAGE_PYTHON" -B "$review/check_quartic_field.py"
~~~

## Statements for Lean

- Check the incidence-slot budgets and the two-crossing condition by finite enumeration on the nine-line arrangement.
- Check the conic tangency and hourglass identities and the four quartic square identities by polynomial normalization.
- State the square-class specialization lemma on the smooth open where the kept entries are units. The general Kummer genus and Faltings steps remain external to the finite certificates.

## Next

1. Use \(C_{\rm sm}\cap U_A\) in C2(b) and distinguish the relative arithmetic of quadratic conics from their rational intersection bound.
2. Record the fourth relation in the quartic field certificate and use simultaneous symmetry of the conic and the kept cell set in future merges.
