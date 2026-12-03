> **Unrefereed import.** Copied from the note `CubeTransfer.md` of the owner's earlier squares attack (paused December 2026; previously unpublished; work done by AI agents under the direction of [@i-kacba](https://github.com/i-kacba)). The text is sanitised and otherwise unchanged: links to material that was not imported are replaced by plain text. Only the sections on the single-axis surface S ⊂ E³ and the two-axis surface T ⊂ E⁶ are imported; the sections on axis ranks and heights are omitted. Where the note says that something is kernel-checked or checked in Lean, that check was made in the earlier project (Lean 4.33.1) and has not yet been ported to this repository. The earlier board `m+a, m−a−b, m+b / m−a+b, m, m+a−b / m−b, m+a+b, m−a` is our layout with **a = S, b = D**. Status labels: [REPORT.md](REPORT.md).

# Transfer from the semi-magic cube workshop

## Why the cube lift fails and the square lift works

In `WholeSquareTwistCoupling.md` the cube grid becomes a fourfold in `E⁶`, where `E:Y³−X³=1`. Freezing the twist ratio and two rows leaves a curve through every grid, so every grid lies on an anomalous curve when `s≤4`. When `s≥5`, the marked point generates a subgroup of dimension at least two. The rows of a semi-magic grid are mutually unconstrained.

Bremner's lift gives the square analogue. `board_seven_sums` shows that three progressions of squares with one common difference `c` and arbitrary middles `L,M,H` give seven equal lines, namely the rows, the columns and one diagonal. `board_last_diagonal_iff` shows that **the second diagonal is exactly `L+H=2M`** (WitnessElliptic (Lean module `WitnessElliptic.lean` of the earlier project, not yet ported)). In the normal form `m+ia+jb`, the three grid rows are progressions of difference `b` with middles `m−a, m, m+a`. The columns are progressions of difference `a` with middles `m−b, m, m+b`.

Put `E: Y²=X³−X`. The map `(x,y)↦(x/b, y/b^{3/2})` sends `E_b: y²=x³−b²x` isomorphically onto `E` over `ℚ(√d)`, where `d` is the squarefree part of `b`. The row points become `P_i∈E(ℚ(√d))`. They have rational abscissae `X_i=(m+(i−1)a)/b`. All twists land on the **same** surface

```text
S = closure of { X(P₀) + X(P₂) = 2 X(P₁) } ⊂ E³,
```

which is defined over `ℚ`. Fixing two rows fixes `X₂=2X₁−X₀`, so the third point is determined up to sign. Unlike the cube lift, the fibre over two fixed rows contains no one-dimensional family. Ordinary curves on `S` do pass through every point. The argument below excludes only positive-dimensional cosets, which are what Habegger's theorem removes.

`official_implies_common_model` checks in the kernel that a full square gives this datum for its rows on the twist `b` and for its columns on the twist `a`. The datum includes the split two-descent squares `dX`, `d(X±1)`, the progression, `X₁=m/b≠0` and `X₀≠X₁≠X₂`. Lean (Lean module `CubeTransfer.lean` of the earlier project, not yet ported)

**How the hypotheses enter.**

- *First diagonal:* one common difference, so one curve.
- *Second diagonal:* the equation of `S`. Without it the locus is all of `E³`, where every point is anomalous.
- *Positivity of the centre:* `X₁≠0`. This excludes the CM cosets below, which are exactly the centre-zero configurations.
- *Distinctness:* `a≠0` gives `X₀≠X₁`, which excludes the collision cosets. `b≠0` makes the twist and the normalization defined. The other collisions `a=±b`, `±2b`, `2a=±b` play no role in the geometry. For squares they are excluded anyway by `distinct_iff` (GridCollisions (Lean module `GridCollisions.lean` of the earlier project, not yet ported)).

## Classification of cosets on S

`E(ℂ)=ℂ/Λ` with `Λ=ωℤ[i]`, `X=℘`, `[i](X,Y)=(−X,iY)` and `End(E)=ℤ[i]`.

**`S` is geometrically irreducible.** Project to `(P₀,P₂)`. The fibre is `±P₁` with `X(P₁)=(X₀+X₂)/2`. On a generic slice with `P₂` fixed, the radicand `g=f((X₀+X₂)/2)`, where `f(t)=t³−t`, is a cubic in `X₀` with roots `−X₂` and `−X₂±2`. These are distinct from `0,±1`, so neither `g` nor `g·f(X₀)` is a square in `ℚ̄(X₀)`. The boundary follows from the homogeneous relation `X₀Z₁Z₂+X₂Z₀Z₁=2X₁Z₀Z₂` on `(P¹)³`: if one abscissa is infinite, so is another. The closure in `E³` therefore adds exactly the three curves `{O}×{O}×E`, `{O}×E×{O}` and `E×{O}×{O}`. The middle curve is reached with `P₁` fixed: take `X₀=s`, `X₂=2X(P₁)−s` and let `s→∞`. After a choice of ordinates both outer points tend to `O`.

**Every positive-dimensional coset in `S` is one of:**

1. *Boundary:* `{O}×{O}×E`, `{O}×E×{O}` or `E×{O}×{O}`. On each, at least two of the points are `O`.
2. *CM:* `{(αs+p, T₀, [±i](αs+p))}` with `T₀=(0,0)`. These have `X₁=0` and `X₂=−X₀`.
3. *Collision:* `{(αs+p, ±(αs+p), ±(αs+p))}`. These have `X₀=X₁=X₂`.

*Proof.* A one-dimensional abelian subvariety is `{(αs,βs,γs)}` with `α,β,γ∈ℤ[i]`. Compose an isogeny `E→B` with the projections. Its translate by `(p,q,r)` is arbitrary, so torsion translates are included. A coefficient may be zero, which gives a constant projection. Coefficients of norm greater than one give curves of degree `N(κ)>1` in that coordinate.

If the coset meets the affine part, `x(αs+p)+x(γs+r)−2x(βs+q)` vanishes identically. Near a pole `u₀`, `℘(κ(u−u₀)+λ)=κ⁻²(u−u₀)⁻²+O((u−u₀)²)`. Hence the sum of the double-pole coefficients vanishes at every point. Clearing `α²β²γ²` gives exactly `pole_balance`. Unless `γ²=−α²`, the three pole sets coincide at every point. If `γ²=−α²`, the middle function has no pole, which is impossible for `β≠0`. Both cases rest on `gaussian_two_ratio`: neither `2` nor `−2` is a square in `ℚ(i)`.

The pole set `P_κ` is a coset of `ker[κ]`. Equal cosets have equal kernels, so `β=εα` and `γ=ε'α` with units, and the balance becomes `1+ε'²=2ε²` (`unit_balance`). Thus `ε²=ε'²=1`. Equal cosets then force `q=±p` and `r=±p`, which is family 3.

If `β=0`, the pole sets of the other two coordinates coincide and `γ=±iα`. The equality of the sets gives `r=[±i]p`, and the constant term forces `X(q)=0`, which is family 2 (`cm_coset`). If `β≠0` and one of `α,γ` vanishes, the balance would give `β²=2γ²` or `β²=2α²`, which is excluded.

A coset contained in the boundary is family 1. A two-dimensional coset would equal `S` and would contain one-dimensional cosets in infinitely many directions. Only the finitely many directions above occur. ∎

**Kernel scope of this section.** Lean checks `pole_balance`, `gaussian_two_ratio`, `unit_balance` and `cm_coset`. The uniformization, the pole-set and kernel argument, irreducibility and the boundary computation are written.

## Theorem A: rank at most one

Habegger, *Intersecting subvarieties of abelian varieties with algebraic subgroups of complementary dimension*, Invent. Math. 176 (2009) 405–447, preprint dated 10 July 2008, p. 2. Let `A` be an abelian variety and `X⊂A` an irreducible closed subvariety, both over `ℚ̄`, with a Néron–Tate height from a symmetric ample bundle. **Theorem 1:** for every integer `s` there is `ε>0` with bounded height on `X^{oa,[s]}(ℚ̄)∩C(A^{[s]},ε)`. Here `A^{[s]}` is the union of all algebraic subgroups of codimension at least `s`, not necessarily connected. `X^{oa,[s]}` removes every irreducible `Y⊂X` contained in a coset `H` with `dim Y ≥ max{1, s+dim H−dim A+1}`. [Preprint](http://user.math.uzh.ch/habegger/abvar.pdf) · [Journal](https://doi.org/10.1007/s00222-008-0170-6)

Take `A=E³`, `X=S` and `s=2`. The removed `Y` are curves equal to one-dimensional cosets, or `S` itself if it were a coset. So `S^{oa}` is `S` minus families 1–3. An admissible full square has three finite abscissae, `X₁≠0` and `X₀≠X₁`, so it lies in `S^{oa}`. Theorem 1 asks only that `X` be an irreducible closed subvariety over `ℚ̄`. `S` is a Zariski closure and geometrically irreducible. The three boundary curves are cosets and are removed together with the other anomalous curves, so nothing else changes.

The torsion of every congruent twist is its full 2-torsion. If the row points span rank at most one, then `P_i=k_iG+t_i` with `t_i∈E[2]`. The triple therefore lies in the algebraic subgroup `{(k_is)}+E[2]³`, which has dimension at most one and so codimension at least two. Theorem 1 with `ε=0` bounds `ĥ(P_i)`, hence the Weil height of the rational numbers `X_i=(m+(i−1)a)/b`. Northcott leaves finitely many ratios `(m:a:b)`. The centre `m=e²` is a square, so a rescaling preserving squarehood is by a square, and the primitive square is determined. The points have degree at most two over `ℚ`, but only rationality of `X_i` is used. Columns on `E_a` are symmetric.

**Not covered.** `Γ∩[i]Γ` is torsion, since `[i]` moves the twist `d` to `−d`. Hence the `ℤ[i]`-rank equals the `ℤ`-rank, and three points of rank two lie only in subgroups of codimension one. The truncated cone `C(A^{[2]},ε)` extends the bound to rank-two triples whose second component has relative height at most `ε`. No explicit `ε` is extracted here. Corollary 1 of the same paper gives finiteness for CM curves only on `(E^g)^{[1+s]}`. For `s=2` these are torsion points, so it adds nothing.

## Theorem B: one fixed class

Fix squarefree `d` and put `S_d=φ_d^{-1}(S)⊂E_d³` over `ℚ`. Faltings (*Diophantine approximation on abelian varieties*, Ann. Math. 133, 1991) writes `S_d(ℚ)` as a finite union of `x+B(ℚ)` with `x+B⊂S_d`. `φ_d` maps cosets to cosets, so by the classification every coset through an admissible rational point is a point. Hence only finitely many primitive full squares have `[b]=d`, and by transposition the same holds for `[a]`.

Conversely, finitely many primitive squares give a finite menu. Thus **global finiteness ⇔ a finite set `D` of squarefree classes containing `[a]` or `[b]` for every primitive full square.** This transfers `absolute_gap_iff_raw_menu`. The cube version needs two inequivalent classes on one axis, because a single class leaves its rows free. For squares the second diagonal removes that freedom. An effective version would need an effective Mordell–Lang argument on `S_d`.

For a quantitative bound, Caro and Garcia-Fritz classify the positive-dimensional cosets for the abscissa relation and bound the complement in a group of rank $r$ by $C^{1+r}$. On the image of $E_d(\mathbb Q)^3$ the rank is $3r_d$, where $r_d$ is the rank of the whole curve. The ratios $X_i+j$ determine a unique primitive board. Smith bounds every fixed exponential moment of $r_d$ over squarefree $d$ and the density of $r_d\ge2$. Cauchy–Schwarz gives $O(Y\exp(-c\sqrt{\log\log\log Y}))$ boards with at least one step class $d\le Y$, at any height. It follows that $o(E^{2/7})$ boards with center root at most $E$ have a rank-two axis. Manuscript, §8 (earlier working manuscript; imported passages are in `manuscript-*.tex`) · [Caro–Garcia-Fritz, Theorems 1.2–1.3](https://arxiv.org/abs/2310.17592) · [Smith I](https://arxiv.org/abs/2207.05674) · [Smith II](https://arxiv.org/abs/2207.05143)

## Next direction: both axes on one surface

Put the rows and the columns on one surface `T⊂E⁶` with parameters `r=m/b` and `t=a/b`. The row abscissae are `r−t, r, r+t` and the column abscissae are `(r−1)/t, r/t, (r+1)/t`. Suppose the row points span rank at most two, and so do the column points. Then each triple satisfies its own relation, and the six points lie in an algebraic subgroup of codimension at least two in `E⁶`. That is enough for Habegger's Theorem 1 with `s=dim T=2`, which would extend A to rank at most two on both axes. Its definition of `X^{oa,[s]}` makes two premises necessary:

1. `T` lies in no coset of codimension one;
2. every curve of `T` contained in a coset of codimension at least two is either excluded or avoided by full squares.

**Premise 1 holds.** The argument comes from an earlier note of the same attack and is written; its finite steps are kernel-checked. Over `K=ℚ̄(r,t)` put `L_ij=r+it+j`.

- The six radicands of `y²=x³−x` are the row products `∏_j L_ij` and the column products `t⁻³∏_i L_ij`.
- Suppose a subproduct with exponents `u_i, v_j ∈ {0,1}` were a square. Its order along each of the nine distinct lines `L_ij=0` is `u_i+v_j`, which must be even, so all six bits agree. Its order along `t=0` is `−3Σv_j`, which is odd when all bits are 1. So only the empty product is a square (`divisor_parity`).
- The six classes are therefore independent. The cover of degree 64 is geometrically irreducible, and its Galois group contains the six single sign changes.
- Suppose a relation `Σα_kP_k=Q` with `α_k∈ℤ[i]` held on all of `T`. Changing only the sign of `Y_i` and subtracting gives `2α_iP_i=0` (`sign_change`). Each projection is nonconstant, so `α_i=0`. Hence `T` lies in no proper coset.

Lean (Lean module `CubeTransferTwoAxis.lean` of the earlier project, not yet ported) · Kernel log (output log of the earlier project, not imported)

**Premise 2 is open.** Fixing one row projection and one column projection determines $(r,t)$ uniquely away from the zero cells. If both triples have rank two, both squarefree parts must satisfy the strict inequalities in the first section. More precisely, a rank-two axis needs a progression whose largest square, after division by the square of the line's root gcd, exceeds $K_n^7$. Classifying the remaining curves and proving finiteness on this locus are open.

## What is proved where

| Claim | Status |
| --- | --- |
| Full square ⇒ admissible datum on one twist, for rows and for columns | Kernel: `official_implies_common_model` |
| Pointwise polar balance, `±2` not a square in `ℚ(i)`, unit balance, CM coset on `S` | Kernel: `pole_balance`, `gaussian_two_ratio`, `unit_balance`, `cm_coset` |
| Uniformization, pole sets as cosets, irreducibility of `S`, boundary, completeness of families 1–3 | Written argument (this note) |
| Rank one on a full axis is impossible | Heard, Theorem 1.1, via primitive divisors. The older Habegger argument gives finiteness. |
| Independence at the seventh-power threshold and exclusion of $(1,2,3)$, $(1,2,5)$ and $(3,4,5)$ at every height | Lean checks the duplication estimates, the lattice classification below $3L$, the signed secants and every position of the doubled point. Lean also checks the height limit, the board reduction at 19, the finite-field group order, and the implication from the first formal digits. The strict lattice theorem and its equality example (Lean module `AxisRankLatticeSeven.lean` of the earlier project, not yet ported) are kernel-checked from the two congruences on relations. Full-depth local coefficient sums (earlier note `AxisRankPhysicalSecantFullDepth.md`, not imported), the odd zero-sum difference (Lean module `AxisRankPhysicalSecantRelation.lean` of the earlier project, not yet ported), the triangle bound (Lean module `AxisRankLatticeTriangle.lean` of the earlier project, not yet ported) and lattice product bounds (Lean module `AxisRankLatticeSupport.lean` of the earlier project, not yet ported) have Lean proofs. Lean also checks the dyadic zero-sum difference (Lean module `AxisRankPhysicalSecantDyadicDifference.lean` of the earlier project, not yet ported) for an affine relation and its primitive-board specialization. The line-content and character proof, the seven-height lattice argument, the support theorem and the exponent-eight classification have written proofs. |
| B: finiteness at one class, and the menu equivalence | Written; uses Faltings 1991 |
| C: no admissible rank-one point with multipliers at most 20, over all twists | PARI computation with self-checks and planted roots; no kernel certificate |
| Two-axis surface `T⊂E⁶` lies in no proper coset | Written; parity and sign-change steps in the kernel: `divisor_parity`, `sign_change` |
| Anomalous curves of `T` in codimension ≥2 | Open |

Kernel log: CubeTransfer.log (output log of the earlier project, not imported). Lean 4.33.1, formal-conjectures `9097e2f90e66d2f6244209cb1c07f7120d17ec53`. The axiom audit lists only `propext`, `Classical.choice` and `Quot.sound`.
