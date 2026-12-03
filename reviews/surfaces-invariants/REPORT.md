# Referee report on the magic-square surfaces

The no-line theorem survives. The independent census reproduces the geometric component table and finds a constant nonsquare ratio on every nondegenerate line with a lift of geometric genus at most one. These lines carry zero admissible rational boards. The 69 lines form a search set. Exactly 41 of them support a lift of genus at most one for some seven-, eight- or nine-square configuration. [Report under review at dc583b8](https://github.com/i-kacba/magic-square-curves-lean/blob/dc583b861dea0462e713a589513716e63ed39d38/surfaces/invariants/REPORT.md)

| Claim | Verdict | Status of the citable result below |
|---|---|---|
| §7, geometric line formula | Confirmed with caveats. Use the reduced components dominating the line. The asserted disjointness is an error. | written proof, independently refereed |
| §7, 69 special lines and component table | Error in the interpretation of 69. The 69 candidates and the full table agree with the independent computation. Eligible line counts are 41, 17 and 3 for seven, eight and nine squares. | computer algebra / numerics only |
| §7, arithmetic and no infinite family on a line | Confirmed with a proof correction. Apply Faltings to every high-genus case, including special lines of high genus. Every nondegenerate low-genus case has a nonsquare witness. | written proof, independently refereed |
| §2, automorphisms, labels and isomorphisms | Confirmed for the arrangement and for the isomorphism criterion in general type. The four six-square pairs are exhaustive as arrangement equivalences and as polarized isomorphisms. Exhaustiveness for abstract K3 isomorphisms has a gap. | written proof, independently refereed |
| §§3–5, nodes, invariants and canonical map | Confirmed. The exact numerical identities and the canonical embedding of the seven-square model hold. The point-count interpolation uses floating point with exact integer checks. | written proof, independently refereed |
| §8, named thresholds and node covers | Confirmed with caveats. None of the named tests yields global quasi-hyperbolicity for a seven- or eight-square surface. The node cover gives restricted finiteness on `8a`. The blanket claim about every node-count criterion is unsupported. | written proof, independently refereed |
| §9, degeneracy | Confirmed for distinct nonzero entries. Positive entries impose a separate real condition. A full geometric classification also enumerates the boundary curves. | written proof, independently refereed |

## Statements that can be cited

### Lifts of lines and arithmetic

**Geometric formula** (`written proof, independently refereed`). Work over an algebraically closed field of characteristic zero. For a line $L$, put $b=1$ if $L$ is a branch line, and $b=0$ otherwise. Let $n$ be the number of distinct intersections with the other selected lines. There are $2^{k-b-n}$ reduced irreducible curves dominating $L$ in the preimage on the minimal resolution. Each is smooth. The sign group acts transitively on them. Each maps to $L$ with group $(\mathbf Z/2)^{n-1}$, with index 2 at each of the $n$ branch points. For such a component $C$,

$$
g(C)=1+2^{n-3}(n-4),qquad
\deg \sigma(C)=2^{n-2},qquad
K\cdot C=(k-6)2^{n-2},qquad
C^2=(n-k+2)2^{n-2}.
$$

The restricted ratios of the nonzero forms identify forms with the same zero, modulo constant factors. Taking one form per group, the $n-1$ ratios with a fixed denominator are independent modulo squares by their valuations at the other $n-1$ points. Their extensions have rank $n-1$. This gives the component degree and count from the degree $2^{k-1-b}$ of the reduced generic fibre. Riemann–Hurwitz gives the genus. The square-coordinate morphism pulls back a plane line to twice the projective hyperplane class. Adjunction gives $C^2$ after checking smoothness.

At a smooth point over at most one branch, the local coordinate square map gives a smooth branch of each component. At a selected double point off the branch-line case, the two local branches have opposite values of $x_c/x_d$ for the two vanishing cell forms. This ratio is constant on an individual component, so each local branch belongs to a different global component. If $L$ itself is one of the two branches, the reduced inverse image is smooth locally. At a triple point, use the normalized cover of the plane blown up there. A nonbranch line has a direction away from the three branch directions, and its lift meets the exceptional curve transversely by the local square map. In a branch direction the inertia generators are $e_c$ and $e_a+e_b+e_c$, where $c$ is the branch line and $a,b$ are the other two. They are independent, so the two transverse coordinates both pull back to squares and the reduced lift of $L$ is again smooth and transverse to the exceptional curve.

**Exact census** (`computer algebra / numerics only`). The 20 multiple points give 69 distinct joining lines, including all nine cell lines and all eight coincidence lines. For a nonbranch line, one multiple point can reduce the number of zeros by at most two. Thus $n\le4$ for $k\ge7$ requires two multiple points. A branch line is already in the search set. Testing all labelled subsets gives the following counts of distinct lines. The three eligible lines for $k=9$ are $S=0$, $D=0$ and $m=0$.

| Squares required | Lines with a genus-at-most-one lift | Outside the 17 degeneracy lines |
|---|---:|---:|
| 7 | 41 | 28 |
| 8 | 17 | 8 |
| 9 | 3 | 0 |

The eligible sets are nested since dropping a selected cell can only preserve or decrease $n$, including when dropping the branch line itself. The component table for all named configurations agrees entry by entry with the published data. The independent script reports a cell pair and its exact quotient for each of the 57 nondegenerate low-genus pairs $(A,L)$ in the named table, 53 for seven squares and four for eight. It also checks each published quotient. Examples are $l_{(1,1)}/l_{(-1,-1)}=-1/2$ on $3m+S+D=0$ for `7c` and $l_{(0,0)}/l_{(-1,0)}=1/3$ on $2m+S=0$ for `7d`, both genus-zero cases. There are no cases requiring a rank computation. [Independent census](audit_geometry.py) · [Published data](../../surfaces/invariants/lines.json)

**Arithmetic theorem** (`written proof, independently refereed`). For every $A$ of size at least seven, each line has only finitely many projective rational points representing nine distinct nonzero entries with the entries in $A$ simultaneously rational squares after a common scaling. For $L\subset\Delta$ the admissible set is empty. Any line with two rational points is defined over $\mathbf Q$, so a line defined only over an extension presents no further case. For a rational line outside $\Delta$, if $n\le4$, the enumerated ratio $\kappa=l_c/l_d\notin\mathbf Q^{*2}$ would have to equal the ratio of two nonzero squares. Common scaling cancels, so there are no admissible points. If $n\ge5$, all the components have genus at least five. Each is defined over a number field and has finitely many points over that field by Faltings. Every admissible rational board gives a rational lift to the model on the étale locus, where the model and its resolution agree. A single fixed line therefore cannot support an infinite family.

### Symmetries, configuration and isomorphism

**Arrangement** (`written proof, independently refereed`). The projective group is $D_4$, of order eight, over $\mathbf Q$ and over any algebraically closed field of characteristic zero. In the dual grid, the centre is uniquely on four triples and the four grid corners are on three. These corners are a projective frame. A permutation of them must preserve the matching of opposite corners, because exactly those joins contain the centre. This leaves eight maps, all realized by the board action. The checks of possible determinants $0,\pm1,\pm2,\pm3,\pm4$ also justify the same incidence argument in characteristic at least five. The orbit counts $16,8,3,1$ and the named lists follow by applying all signed permutations of $(i,j)$ to the complements and ordering representatives as specified in the report. The Bremner configuration is `7b`. [Independent census](audit_geometry.py) · [Configuration table](../../surfaces/invariants/configurations.json)

The 16 matrices used in the earlier conic comparison really are different linear maps. The scalar $-I_3$ is among them, and projectivization identifies each matrix with its negative. In particular $\operatorname{diag}(-1,1,1)$ is projectively $\operatorname{diag}(1,-1,-1)$, the half-turn. The earlier conic script normalizes its output projectively, so the reported orbit closures use the same eight maps. The correction concerns the description of the group. [Earlier report](../../prior/squares/REPORT.md) · [Conic script](../../prior/squares/scripts/compare_conic_lists.py)

**Surface isomorphisms** (`written proof, independently refereed`). For $k\ge7$ and fields of characteristic zero extending $\mathbf Q$, the resolutions or canonical models are isomorphic exactly when their sub-arrangements are projectively equivalent with all scaling multipliers in one square class. The same test applies to isomorphisms preserving the root-coordinate hyperplane polarization for $k=6$. The canonical class on the resolution is $(k-6)H$, and Picard torsion vanishes by simple connectivity of a smooth complete intersection, the local nodal topology, and the exponential sequence. Thus an isomorphism for $k\ge7$ preserves $H$, also over the original field by injectivity of Picard base change for a proper geometrically integral variety. Taking sections of $H$ identifies the projective embeddings of the singular models.

Each coordinate equation $r_c=0$ is a distinct hyperplane in the web of diagonal quadrics. Indeed, projecting the relation space to any two coordinates is surjective, since the remaining forms span the three-dimensional space. There are at least four remaining forms even for $k=6$, and no four are collinear in the dual arrangement. The singular quadrics have exactly these hyperplanes as discriminant components, with generic kernel the corresponding coordinate axis. A map of embeddings is therefore monomial, and the multipliers are squares up to common scaling. Conversely, square roots of the multiplier ratios construct a monomial isomorphism. The geometric automorphism group for $k\ge7$ has kernel the projective sign group and quotient the arrangement group. The result gives eight distinct seven-square and three distinct eight-square isomorphism types over $\overline{\mathbf Q}$.

The only projectively equivalent configurations in different labelled board orbits are `6a/6c`, `6d/6k`, `6f/6j` and `6h/6i`. The first and third lift over $\mathbf Q(\sqrt{-2})$, and the second and fourth over $\mathbf Q$. The first and third admit no hyperplane-preserving isomorphism over $\mathbf Q$. The cuboid arrangement has six triples, so its root surface has 48 nodes and differs from each seven-square canonical model. Dropping $a,b,c$, or $a+b+c$, gives arrangements equivalent to both `6a` and `6c` over $\overline{\mathbf Q}$. Dropping one of the three pairwise sums leaves four triples and has no match. [Independent census](audit_geometry.py) · [Cuboid data](../../surfaces/invariants/cuboid.json)

### Singularities, invariants and canonical map

**Surface geometry** (`written proof, independently refereed`). The square-coordinate morphism of projective space is finite and $X_A$ is the scheme-theoretic preimage of a plane, a complete intersection of $k-3$ quadrics. Away from the arrangement the Kummer extension is geometrically integral by the single-line valuations. The complete intersection has pure dimension two, is generically reduced and is Cohen–Macaulay, so it is reduced and irreducible. At a point over precisely three branch lines, they form an arithmetic progression in the grid. In an étale neighbourhood the remaining square roots are units and the germ is $x_a^2+x_c^2=2x_b^2$, an $A_1$ singularity. There are $2^{k-4}$ sign choices over each such plane point after projectivization. Over two branch lines local coordinates are independent squares and the root surface is smooth. The isolated singularities and the complete intersection condition give normality.

On the resolution the Chern numbers are $K^2=2^{k-3}(k-6)^2$ and $c_2=2^{k-4}(k^2-9k+24)$. The complete intersection calculation uses a crepant resolution and contributes the same Euler correction $+1$ per node as smoothing. The branch-stratum calculation and the eigensheaf calculation for $\pi_*\mathcal O_{X_A}$ give the same numbers. The latter uses one $\mathcal O(-|I|/2)$ for each even subset $I$ of $A$. Thus $\chi=1+p_g$ and $q=0$. The rows for $k=6,7,8,9$ are as follows.

| $k$ | $K^2$ | $c_2$ | $\chi$ | $p_g$ | $h^{1,1}$ |
|---|---:|---:|---:|---:|---:|
| 6 | 0 | 24 | 2 | 1 | 20 |
| 7 | 16 | 80 | 8 | 7 | 64 |
| 8 | 128 | 256 | 32 | 31 | 192 |
| 9 | 576 | 768 | 112 | 111 | 544 |

For $k=6$ the resolution is K3. For $k\ge7$, $K=\sigma^*\mathcal O(k-6)$, so the resolution is minimal and $X_A$ is the canonical model. For seven squares the canonical system is the seven-dimensional space generated by the root coordinates under $K\simeq H$. The canonical map contracts the exceptional curves and embeds the canonical model as a complete intersection of four quadrics of degree 16 in $\mathbf P^6$. The eigensections in §5 have characters $A\setminus\{c\}$. Their divisors on the resolution are the Cartier pullbacks of $x_c=0$, including exceptional contributions where appropriate. The Hilbert function agrees with the canonical and pluricanonical dimensions in the report. [Invariant audit](audit_invariants.py) · [Canonical check](../../surfaces/invariants/canonical.py)

### Scope of the finiteness criteria

**Published thresholds** (`written proof, independently refereed`). In the table, $\ell$ counts ambient $A_1$ nodes, $c_2$ is on the resolution and $c_2^{\mathrm{orb}}=c_2-3\ell/2$. The BTVA threshold is the strict inequality $\ell>(9/8)(c_2-K^2)$. The Roulleau–Rousseau criterion is $2(K^2-c_2)+3\ell/2>0$. Orbifold BMY gives $\ell\le (2/9)(3c_2-K^2)$. The corrected Bogomolov–De Oliveira estimate from BTVA Remark 4.3 gives the still larger thresholds $105,210,315$ for the displayed cases.

| $k$ | Actual maximum $\ell$ | Orbifold BMY maximum | BTVA minimum | RR minimum |
|---|---:|---:|---:|---:|
| 7 | 40 | 49 | 73 | 86 |
| 8 | 96 | 142 | 145 | 171 |
| 9 | 256 | 384 | 217 | 257 |

Only `9a` satisfies BTVA’s global criterion among these surfaces. None satisfies RR’s strict inequality, with `9a` at equality. These are sufficient criteria, so failure says only that the criterion in question supplies no global result. Miyaoka 2008 Theorem 1.1 and Corollary 1.2 require $K^2>c_2$ for the stated genus-only bounds. Theorem 1.3 and its consequences still supply boundedness for special classes of curves. Lu–Miyaoka 1995 Theorem 1(4) and Corollary 1 give $K\cdot C\le 3c_2-K^2+4g(C)-4+n_{\mathrm{ord}}$ and finiteness for $g(C)\le1$ with $n_{\mathrm{ord}}$ bounded. Here $n_{\mathrm{ord}}$ counts ordinary double and ordinary triple points of the **curve on the smooth resolution**. Those singularities are intrinsic to the curve. [BTVA, Example 4.1 and §7](https://arxiv.org/abs/1912.08908) · [RR, Theorem 1, Proposition 7 and §5](https://arxiv.org/abs/1303.3377) · [Miyaoka 2008](https://doi.org/10.2977/prims/1210167331) · [Lu–Miyaoka 1995](https://doi.org/10.4310/MRL.1995.v2.n6.a1)

**Node covers** (`written proof, independently refereed`). Over an algebraic closure, for a selected arithmetic progression of cells $a,b,c$, the hyperplane $x_a+ix_c=0$ cuts twice its reduced support on the canonical model, by $x_a^2+x_c^2=2x_b^2$. Its divisor on the resolution has odd multiplicity one on each exception over their triple point. At any other node, at least one of $x_a\pm ix_c$ is a unit whenever the other vanishes, so the chosen section has even order there. Consequently each full fibre of nodes over a triple point has total exceptional class congruent to $H$ modulo $2\operatorname{Pic}$. Taking an even number of such fibres gives an even branch divisor. Primitivity of $H$ follows from simultaneous resolution and integral Lefschetz for the smooth complete intersection, so an odd number of full fibres cannot be even by itself.

For a double cover branched at $n_b$ of these nodes, the minimal resolution of the cover has $K_{\widetilde Z}^2=2K^2$ and $c_2(\widetilde Z)=2c_2-3n_b$. One can obtain the Chern numbers by double-covering the resolution along the even exceptional divisor and contracting one resulting $(-1)$-curve per branch node. Thus `8a` admits a cover of all 96 nodes with $K_Z^2=256$ and $c_2(Z)=224$. The same construction over the eight triple points of the nine-square surface gives a smooth cover with $K_Z^2=1152$ and $c_2(Z)=768$. Even a cover of all nodes of `8b` or `8c` would fail $K_Z^2>c_2(Z)$. For any finite quasi-étale cover $Z\to X_A$ of degree $d$, use the local universal cover of each $A_1$ point. The orbifold Euler number multiplies by $d$, and any residual $A_1$ points add $3/2$ each on resolving them. Hence $K_{\widetilde Z}^2-c_2(\widetilde Z)\le d(K^2-c_2^{\mathrm{orb}})\le -4d$ for every $k=7$. This includes non-Galois covers with mixed local ramification over a single base node.

On `8a`, for a nonexceptional $C$ of geometric genus at most one, a bound on $C\cdot\sum E$ on the resolution bounds the genus of any normalized lift to $Z$ by Riemann–Hurwitz. Miyaoka’s degree bound on $Z$ and projection of canonical degrees then bound the degrees of the images. A bounded collection of genus-zero or genus-one curves on a general-type surface is finite. A positive-dimensional family would sweep the surface, and after normalization and base change would dominate it generically finitely by a surface fibred in curves of genus at most one. Such a surface cannot be of general type. Here $C\cdot\sum E$ controls branching of the normalized pullback, even when individual node passages have high multiplicity. This supplies restricted finiteness on `8a`.

**Additional partial bound on `8a`** (`written proof, unrefereed`). BTVA Proposition 3.1 actually yields finiteness of geometric genus-at-most-one curves whose images pass through at most **26 distinct ambient nodes** of `8a`, regardless of multiplicities there. With $r$ exceptional curves removed, the coefficient of $m^3$ in their lower bound is

$$
\frac{18(K^2-c_2)+16\ell+11r}{108}.
$$

It is $(-768+11r)/108>0$ at $r=70$ for `8a`. On the resolution choose a smooth pullback of a general hyperplane missing all nodes. Requiring vanishing along it costs at most $O(m^2)$ conditions, since a symmetric power on the fixed smooth hyperplane section has rank $m+1$ and embeds into a sum of $m+1$ line bundles of degree $O(m)$. BTVA Proposition 6.2 then gives finiteness of complete genus-at-most-one curves avoiding the selected 70 exceptional curves. There are finitely many choices for those 70. This uses Proposition 3.1's convention that $r$ counts the exceptional curves **removed**. The “less than $r$” sentence in their §1.4.3 does not express that count. At least $r$ ambient nodes must be avoided to apply this argument. Even at $r=\ell$ the coefficient is negative for every $k=7$ and for `8b` and `8c`. [BTVA, Propositions 3.1, 3.3, 3.6 and 6.2](https://arxiv.org/abs/1912.08908)

### Degeneracy and the classification target

**Boundary** (`written proof, independently refereed`). The reduced zero locus of $\prod_{c\in\mathrm{grid}}l_c\cdot SD(S+D)(S-D)(S+2D)(S-2D)(2S+D)(2S-D)$ has 17 lines. The nine cell forms detect a zero entry and the eight primitive difference directions detect all repeats. The homogeneous polynomial has degree 17. Pulling back its zero locus gives exactly the excluded algebraic boundary for rational boards with nine distinct nonzero entries, independent of $A$. If positive entries are required, test that the nine entries admit a common sign under projective rescaling. A common positive square scaling can clear denominators while preserving squarehood and strict inequalities.

The geometric genus-at-most-one curves entirely within the boundary consist of the exceptional curves and the qualifying components over the 17 lines. They are given by the line formula and incidence enumeration. A complete geometric classification combines this boundary list with a list of the curves meeting the open set. For the arithmetic finiteness application off the boundary, a low-genus curve can contribute infinitely many rational points only if it descends to $\mathbf Q$ and has infinitely many such points. A non-descending component meets a distinct conjugate in finitely many points.

## Defects to correct

1. **Proposition 7.1, disjointness and total inverse image.** On `7b`, take $L=\{2m+S+D=0\}$ through $P=(1:-1:-1)$. Precisely $l_{(1,0)}$ and $l_{(0,1)}$ vanish at $P$, both selected. Locally the inverse image has equation $x_{(1,0)}^2+x_{(0,1)}^2=0$. Its two branches intersect at a smooth point of the surface, so resolution leaves the intersection intact. Over a selected triple point the total inverse image also contains exceptional curves. State the proposition for the reduced curves dominating $L$ and their disjoint normalizations. [§7](../../surfaces/invariants/REPORT.md#7-curves-over-lines)
2. **Theorem 7.2, proof split and headline count.** Use $n\le4$ versus $n\ge5$. For instance $m-3S-2D=0$ is special, outside the boundary, and has $n=7$, $g=49$ and no proportional pair on `7a`. Its two full-arrangement intersection points are $(1:-1:2)$ and $(1:1:-1)$, where the vanishing pairs contain the respective released cells $(-1,0)$ and $(1,0)$. This invalidates the assertion that every nondegenerate special line has the ratio obstruction on every configuration. The theorem concerns infinite families on a single line. Its conclusion leaves isolated boards on high-genus lines possible. [§7](../../surfaces/invariants/REPORT.md#7-curves-over-lines) · [Line audit](audit_geometry.py)
3. **Earlier conic comparison, denominator of the group order.** Replace “16 projective symmetries” with eight projective maps represented by the 16 matrices in that script. [Earlier report](../../prior/squares/REPORT.md) · [Conic script](../../prior/squares/scripts/compare_conic_lists.py)
4. **§8, overbroad finiteness headings.** Replace “no node-count criterion can ever apply” with failure of the named global sufficient inequalities. The Miyaoka 2008 Theorem 1.3 statement needs a restriction to uniform genus-only degree bounds. For example its Corollary 1.4 gives bounds for smooth curves with nef $K$ despite $K^2<c_2$. The “best even double cover” column optimizes over unions of full triple-point fibres. Its maximum over arbitrary even sets is not established by that argument. This does not affect the negative tests for seven squares, `8b` and `8c`, or the cover constructed for `8a`. [§8](../../surfaces/invariants/REPORT.md#8-which-finiteness-theorems-apply) · [Miyaoka 2008, Corollary 1.4 and Remark A](https://doi.org/10.2977/prims/1210167331)
5. **§11, floating point in point-count reproduction.** The coefficients are proposed by `numpy.polyfit` and then checked over the integers at five primes. The claim that the only floating-point step is a root-on-unit-circle test is false. Describe the floating-point proposals and exact checks, or replace the fitting step by the exact stratum polynomials. [Point counts](../../surfaces/invariants/pointcounts.py)

## Gaps and uncertain claims

- The six-square equivalence search classifies **polarized** K3 models. An abstract K3 isomorphism need not preserve $H$ because $K=0$. The positive isomorphisms from the search stand. Exhaustiveness for unpolarized isomorphisms, and rational non-isomorphism of the two twisted pairs without a polarization condition, require a separate argument. The report's `isomorphic_over_Q` field should be read as a polarization statement for these rows. [§2](../../surfaces/invariants/REPORT.md#2-symmetries-and-the-named-configurations)
- The threshold comparisons do not settle quasi-hyperbolicity of the eleven seven- and eight-square surfaces. The sources consulted were BTVA, RR, Miyaoka, Lu–Miyaoka, Stoll–Testa's cuboid question, and the literature survey's references. These checks do not certify a universal literature-negative claim. Section 6 and the cuboid Picard transfer that depends on it are outside this review. [Literature survey](../../literature/REPORT.md)

## Optional wording and reproduction

Call the JSON flag `rational_points_possible` something such as `all_constant_ratios_square` if it is exposed to readers. A trivial constant obstruction alone leaves the existence of rational points undecided. The ratio records use a spanning star of pairs in each proportional group and generate all the ratio classes. Listing one nonsquare witness per relevant $(A,L)$ is enough for the line theorem. [Line data](../../surfaces/invariants/lines.json)

From the repository root, with Python 3 and no random seeds:

```sh
python3 -B reviews/surfaces-invariants/audit_geometry.py
python3 -B reviews/surfaces-invariants/audit_invariants.py
.venv/bin/python -B surfaces/invariants/canonical.py
```

The two audit scripts use only the standard library. The geometry script enumerates incidence bijections for the projective equivalences and restricts forms via the cross product with the candidate line. It reads the published JSON for comparison and prints the witness pairs. The invariant audit uses exact plane and stratum counts to check the stored finite-field records and independently enumerates the root model for `7a` over $\mathbf F_5$, obtaining 104 points and 8 nodes. The canonical script checks the ranks of the quadratic relations and their products in degrees at most three. The $P_2$ values for $k=8,9$ use the complete intersection Hilbert polynomial. The checks took about 2, 18 and 8 seconds of elapsed compute time, respectively, on one core. [Geometry audit](audit_geometry.py) · [Invariant audit](audit_invariants.py)

## Statements for Lean

1. Enumerate the 20 multiple points, 69 joins and 17 boundary forms. For each subset obtained by removing at most two of the nine cells, compute $n$ and certify the 41, 17 and 3 eligible-line counts.
2. Certify the witness ratios by $l_b-\kappa l_a$ proportional to $L$, with exact rational square exclusions. State the line theorem with named hypotheses for the Kummer genus calculation and Faltings.
3. Certify the board orbit labels, the determinant and incidence criteria for the arrangement group, and the arithmetic identities for nodes and Chern numbers.

## Next

1. Apply the corrections to the geometry report and the earlier conic comparison, then cite the corrected line theorem.
2. Use the `8a` many-node condition as a route to constrain any unbounded family, and independently referee the deduction from the partial BTVA bound.
3. Mark six-square equivalences as polarized whenever a classification is stated. The abstract K3 isomorphism problem can be addressed separately if needed for a downstream claim.
