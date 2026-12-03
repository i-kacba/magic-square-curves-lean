# Referee report on the six-line K3 Picard numbers

The review covers `surfaces/picard/REPORT.md` at revision `b82eb4e`. Configuration names follow `surfaces/invariants/NAMES.md`. The character decomposition and the characteristic-zero Picard numbers of 6e, 6g and 6n also have the independent proof in [the Picard conflict review](../picard-conflict/REPORT.md).

## Verdict

| Claim | Verdict | Scope |
|---|---|---|
| All sixteen geometric K3 Picard numbers | Confirmed with stated caveats | The lower-bound curves and van Luijk certificates give the reported ranks for both models. Several claims about auxiliary data need correction. |
| Seven-square Picard numbers | Confirmed | In order 7a through 7h they are 60, 57, 61, 56, 56, 58, 54, 54. |
| Nine-square bounds and eight-line pieces | Confirmed | The six-line weighted transcendental sum is 256. The nine eight-line pieces have total dimension 87 and total transcendental dimension at least 54. |
| Character accounting and nodes | Confirmed as rational Hodge structures, with an error in the Galois formulation | The 78 and 766 dimensions are accounted for. The node differences can carry a quadratic Galois character. |
| Split curves and the genera of their lifts | Confirmed with stated caveats | The double-plane sheets are rational. Genus on a full square-root surface requires its own parity calculation. The published split-curve total is wrong. |

## Statements safe to cite

### Lower bounds and intersection conventions

**Status — written proof, independently refereed.** The smooth model of the six-line double plane is the double cover of the plane blown up once at each selected double point and, at each selected triple point, once at the triple and once at each of the three ensuing crossings of branch divisors. The branch divisor on this model is a disjoint union of smooth curves. The pullback of a line together with the exceptional curves on the double cover has intersection matrix `⟨2⟩ ⊕ (−A₁)^(15−3n₃) ⊕ (−D₄)^n₃`, with A₁ and D₄ the positive root lattices. It has rank `16+n₃` and lies in the invariant subspace.

If C is a smooth rational plane curve from the split list and its parametrisation gives `f_T|_C=cG²`, the two strict sheets are smooth rational curves on the resolution. In the regular double-cover model each is a graph over the smooth strict transform C̄. Adjunction gives self-intersection −2. The difference `δ_C=C⁺−C⁻` is orthogonal to the invariant lattice and has square `−2(C̄²+4)`, since the total pullback of C̄ has square `2C̄²`.

At a shared selected double point, the first blow-up maps distinct curve tangents to different points of the exceptional line, so the strict sheets contribute zero intersection there. A split conic through a selected triple point is tangent to exactly one selected line, with contact order two. After the first blow-up it goes through the corresponding secondary centre, transversely to both branch components there. The second blow-up then gives one transverse intersection of each sheet with the corresponding arm of D₄ and no intersection with its centre. Distinct curve tangents at the original triple point again separate the strict transforms. A sheet through an ordinary selected double point meets its exceptional A₁ once. At an unbranched intersection of the plane curves, the local contribution to `δ_C·δ_C′` is twice the local plane intersection multiplicity times the relative sign of the sheets. Pairs with a shared tangent at a selected crossing or a common point on only one branch line are flagged and excluded from the rank certificates. For example, the basis conic of 6p meets `S=0` at the two simple roots of `m(m−D)`. Both points, `(0:0:1)` and `(1:0:1)`, are selected double crossings. The two pairs of strict sheets separate on the resolution, giving zero in the Gram matrix.

**Status — computer algebra / numerics only (exact).** The certified basis matrices give additional anti-invariant ranks (4,3,2,1,0) as required. The rank-four matrix for 6p has diagonal (-4) and one off-diagonal pair of magnitude (2). The rank-three matrix for 6o has the same pattern. All the rank-one and rank-two basis matrices are diagonal with entries (-4). Reversing the sign of a chosen sheet changes the signs of its row and column in the anti-invariant Gram matrix, so the recomputation aligns sheet signs before comparing the full matrices. The independent comparison reproduces the flags on 76 pairs. Only certified rows are used for lattice determinants. The rank and determinant checks for the full lattice include the intersections of the chosen sheets with the exceptional curves. [Independent matrix computation](check_lattices.py)

### Upper bounds and comparison with Table 2

**Status — written proof, independently refereed.** At every used prime the selected lines and intersection directions retain their incidences, since all their nonzero determinant minors have absolute value at most four. The canonical blow-ups used above give a smooth model at these odd primes. Over `F_(p^r)`, the two-sheet count minus the base count gives the anti-invariant trace, the sum of `χ(f_T(P))` over the projective plane. Each unbranched exceptional line in the resolution base has a connected double cover branched at two rational points, whose point count equals that of the line. Branch components contribute zero to this trace difference. All exceptional classes on the K3 in the invariant block are rational over the residue field.

Use Newton’s identities with the Frobenius reciprocal relation, then verify additional traces exactly to determine the reciprocal sign. For the rank-18 types, the count of normalized roots of unity already gives a specialization upper bound because all specialized divisor classes contribute roots of unity. The lower bounds give equality. For the rank-19 types, Tate for K3 surfaces at odd primes gives rank 20 in both selected reductions from the normalized Tate factors. Over the field extension fixing all Tate classes, let `q=pⁿ` and let `s_n` be the trace of the two remaining roots raised to the nth power. Artin–Tate gives discriminant square class `−(2q−s_n)`. The Brauer-group order is a square and the rank-20 Néron–Severi form has negative determinant. If the characteristic-zero rank were 20, its lattice would have finite index in both specialized lattices and their discriminants would have the same square class. The distinct classes exclude this. [Auel–Singer, §4.3](https://arxiv.org/abs/2609.09351v1)

| Geometric rank | Types | Primes and discriminant classes for rank 19 |
|---:|---|---|
| 20 | 6a, 6c, 6d, 6k, 6o, 6p | |
| 19 | 6b | (5:-1, 7:-3) |
| 19 | 6f, 6j, 6m | (5:-6, 7:-10) |
| 19 | 6h, 6i, 6l | (5:-6, 11:-2) |
| 18 | 6e, 6g, 6n | One reduction suffices for each, at 5, 11 and 7 respectively |

**Status — computer algebra / numerics only (exact).** The independent trace certificates reproduce the necessary finite-field sums, characteristic polynomials, roots of unity and discriminant classes. The rank-20 discriminant square classes are (-2) for 6a and 6c, (-1) for 6d and 6k, (-6) for 6o, and (-3) for 6p. These classes also follow from the verified full-rank lattices. The computation supplies a third trace at 11 where needed to determine the reciprocal sign exactly. For example, 6h gives `14,196,−2338`. All 190 comparisons between the Galois signs of the split-class bases and the stored polynomials pass. [Exact point counts and reconstruction](check_reduction.py)

**Status — written proof, independently refereed.** The six-root K3 and the six-line K3 double plane have the same transcendental rational Hodge structure with a scaling of the pairing. On the six-root K3 the unique character with a holomorphic 2-form is the product of all six signs. Passing to the associated double plane identifies the transcendental part of that character. Both surfaces have `b₂=22`. The ranks therefore agree with the six-root projection ranks in Auel–Singer Table 2 in all sixteen cases. The discriminant sextics of the nets of quadrics in the last columns of that table are a separate construction. [Auel–Singer, Table 2](https://arxiv.org/pdf/2609.09351v1#page=31)

### Character dimensions and seven- through nine-square ranks

**Status — written proof, independently refereed.** In the blown-up plane model of the full cover, a triple-point exceptional line pulls back to `2^(k−4)` disjoint (−2)-curves. Its inertia is the simultaneous sign of the three branches, and its geometric decomposition subgroup Hₚ is generated by those three signs. The quotient of Hₚ by inertia acts on one rational component as the fourfold cover of the exceptional line branched in three points. The resulting permutation representation on the components contributes one algebraic class to each character disjoint from the triple.

For nonempty T, the character dimension is `3−2|T|+binom(|T|,2)+n₀(T)−n₃(T)`. This comes from the Euler characteristic of the complement of the character’s branch locus in the blown-up plane.

The trivial character has dimension `1+t` for t triple points. For `|T|=2`, the entire character space consists of the node differences. For `|T|=4`, the `n₀(T)` node classes are augmented by one intrinsic anti-invariant class of the double quartic exactly when the four lines have no triple point. Both pieces are algebraic. For `|T|=6`, the transcendental rank is `22−ρ(K̃3_T)`, since any extra node classes are algebraic. For `|T|=8`, the double cover has three holomorphic 2-forms, so its transcendental rank is at least six and at most its character dimension. This gives
`rho = b₂ − Σ_{|T|=6}(22−rho(K3_T)) − Σ_{|T|=8}rank(T(Oct_T))`.

For an étale Galois statement, the algebraic node class at a disjoint triple p is the line `Qℓ(−1) ⊗ χ_{f_T(p)}`, where `f_T(p)` is evaluated using any rational homogeneous representative. Its square class is independent of that choice. On the double cover it is the difference of the exceptional curves over the two points of the unramified fibre at p. Galois interchanges them precisely when it changes the sign of `√f_T(p)`.

**Status — computer algebra / numerics only (exact).** The independent incidence enumeration gives the following table.

| Type | Six-line multiplicities | Six-line transcendental sum | Picard rank |
|---|---|---:|---:|
| 7a | 6b×4, 6c×2, 6k | 18 | 60 |
| 7b | 6a, 6b, 6d, 6e, 6f, 6g, 6h | 21 | 57 |
| 7c | 6a, 6c×2, 6f×2, 6j, 6o | 17 | 61 |
| 7d | 6d, 6g×2, 6i×2, 6l, 6m | 22 | 56 |
| 7e | 6b, 6f, 6g, 6h, 6m, 6n, 6o | 22 | 56 |
| 7f | 6h×4, 6i×2, 6p | 20 | 58 |
| 7g | 6e×2, 6j×2, 6k, 6n×2 | 24 | 54 |
| 7h | 6e×2, 6l×2, 6n×2, 6p | 24 | 54 |

For the seven-square surfaces `h¹,¹=64`. Every rank in the table is strictly smaller.

The dimensions of the character blocks of sizes 0, 2, 4 and 6 in a seven-square type are (1+t,6t,35-3t,42-4t). They sum to 78, and their node contributions are (t,6t,t,0). On 9a the block dimensions of sizes 0, 2, 4, 6 and 8 are (9,120,198,352,87), summing to 766. The corresponding node contributions are (8,120,120,8,0), summing to 256. In particular only (120) of the (198) classes of size four there are node projections.

The eight-line character dimensions are 9, 10 and 11 for types 8a, 8b and 8c, respectively. Their bounds are `6 ≤ t(Oct) ≤ 9,10,11`. On 9a they occur with multiplicities 4, 4 and 1, so their total transcendental rank is between 54 and 87. The 84 six-subsets have total transcendental rank 256. Thus `766−256−87=423 ≤ ρ(9a) ≤ 766−256−54=456`. The upper bound is incompatible with the lower bound 518 in Auel–Singer Theorem 3. The [Picard conflict review](../picard-conflict/REPORT.md) documents a defect in the supplied intersection matrix. The eight-square intervals 164–167, 157–161 and 147–152 also reproduce. [Independent accounting](check_accounting.py)

### Nondegenerate split curves

**Status — written proof, independently refereed.** Each split line meets the six branches in three distinct selected double crossings. The six-root cover over that line is therefore branched at three places, with parity rank two and rational components. Adding one nonvanishing cell creates at most one new branch place. Depending on whether its zero is one of those three places, the seven-root components have genus zero or one. A split conic has rational sheets on the double plane but can have as many as six branch places on the full square-root cover of the normalisation. The double-plane splitting criterion involves the sum of all six parities at each place, whereas the square-root criterion uses differences between individual cell parities. The genera on the six- and seven-root models were checked separately from these individual parities and compared with the applicable entries of the line and conic censuses.

**Status — computer algebra / numerics only (exact).** Among the 23 split-line records, six are outside the 17-line degeneracy locus. All six give eight rational components on the six-root model. Over the three seven-cell extensions of each, the 18 cases consist of six with 16 rational components and 12 with eight genus-one components. They agree with the refereed line data after simultaneous board symmetry on the line and the cell set. In particular `2m−S=0` for 6d and 6l, `2m−D=0` for 6m, and `3m−S−D=0` for 6a and 6j follow this pattern.

All 68 listed split conics are geometrically nondegenerate. On the six-root surfaces, 35 have lifts of genus 5 and 33 have lifts of genus 9. On their seven-cell extensions the genera are 5, 9, 17, 25 and 33, with respective case counts 16, 6, 46, 86 and 50. Thus none of these extensions belongs among the genus-at-most-one entries of the conic census. For the conic used as the fourth anti-invariant class on 6p, the six-root components have genus 9, and the genera of the seven-root components are 17, 25 and 33 depending on the additional cell. Every eight- or nine-root lift which keeps the six cells of its split record dominates a seven-root component and has genus greater than one by Riemann–Hurwitz. [Refereed line census](../surfaces-invariants/REPORT.md) · [Conic census](../../search/low-degree/REPORT.md)

## Defects

1. **E1 and E3 as written overstate the geometric and arithmetic node statements.** The eight curves over each triple in E1 apply for `k=7`. The general count is `2^(k−4)`. In E3(c) the `n₀(T)` extra lines are algebraic and can carry a nontrivial Galois action after Tate twist. On 9a take `T={(i,j):i=±1}` and `p=(0:1:0)`. This triple is disjoint from T and `f_T(p)=(−1)³(1)³=−1`, so the node difference has the quadratic character of `Q(i)`. The Picard-number calculation is unchanged. The description of the entire resolved quotient as the minimal K3 blown up only at the two points over each disjoint triple also needs the restriction to anti-invariants. An ambient triple with exactly one selected line is a smooth branch point of the original double plane. Blowing it up in the plane and resolving the new crossing upstairs creates invariant exceptional classes there.
2. **The split list has 91 records.** The outcome overcounts it as 120. The file contains 23 lines and 68 conics, counted with their six-line type. Some plane curves occur for more than one type. The square classes listed in the outcome remain correct.
3. **Artin–Tate square-class agreement with `disc L_T` needs equal ranks.** Restrict the statement under “Further evidence” to `ρ=20` in characteristic zero and in the reduction. For 6b the lattice has discriminant `+2^13`, whereas the two rank-20 reductions have square classes −1 and −3. Their difference is the upper-bound certificate.
4. **The raw Frobenius trace coincidences do not hold for all the listed types.** Already at `p=5` the trace is 2 for 6f and −2 for 6j. At `p=101`, the trace is −93 for 6m and 194 for 6f. It is 194 for 6h and 93 for 6l. Qualify or remove the remark before drawing any isogeny conclusions.
5. **The exact certificate should avoid floating-point selection and reconstruction.** The source code uses complex approximate roots to test the surviving candidates and rounds the trace in Artin–Tate. The independent computation uses integer character sums and exact Newton recurrences, with exact cyclotomic factor detection. This repairs the verification gap for the primes cited in the theorem.

## Uncertain concerns

- The point-count audit reproduces the primes required for the theorem. It does not recount each stored trace at every auxiliary prime.
- The six-root lattice analysis in `xa_lattice.sage` and `xa_7b.json` is part of the subject's work in progress. This review verifies the Picard number by decomposition and reviews the genera independently of that work.

## Optional suggestions

- Call the Euler fixed-point check topological Lefschetz. The check used here concerns singular cohomology and Euler characteristics of fixed loci.
- In the double-plane remark about (|T|le4), retain the intrinsic (|T|=4) anti-invariant class when there is no selected triple.
- Export the flagged entries of the full split matrices as missing values rather than partial numbers. The principal submatrices used in the theorem avoid these entries.

## Reproduction

Run from the repository root using Sage's Python. The finite computations use no random sampling. Use the configured compute limiter on a shared machine.

| Command | Check |
|---|---|
| `sage-python reviews/picard-k3/check_reduction.py` | Finite fields, exact polynomial reconstruction and Artin–Tate values at certificate primes. About 45 seconds in the audited run. |
| `sage-python reviews/picard-k3/check_lattices.py` | All split records, unflagged pair intersections, certified Gram ranks, full lattice matrices and determinants. About 48 seconds in the audited run. |
| `sage-python -B reviews/picard-k3/check_accounting.py` | Character dimension by stratum, subconfiguration counts, Picard intervals and the genus census cross-check. About 11 seconds in the audited run. |

## Statements for Lean

The matrix ranks and determinants, the trace reconstruction from finite-field character sums, the exceptional-orbit multiplicities, and the six- and eight-type counts can be stated as finite checks. The Hodge and specialization arguments require separately named geometric inputs.

## Next

1. Correct E1 and E3 before using the statements in arithmetic or Frobenius calculations.
2. Use the exact point-count certificates for the rank table, correct the split-curve total and remove the overbroad discriminant and trace comparisons.
3. Cite the proven Picard intervals with both the six- and eight-line contributions shown.
