# Exotic track: ranked ideas

Track `exotic`, started 2026-12-03. Score = (chance of a checkable result) x (value if it works) / cost,
each on a 1-5 scale. Ideas are killed in one sentence with the reason; killed ideas stay listed.

Notation: cells are `l_(i,j) = m + iS + jD`, `(i,j) in {-1,0,1}^2`; in the dual plane the cell lines are the
3x3 grid of points `(i,j)`. `X_k` is the `(Z/2)^(k-1)`-cover branched along `k` chosen cell lines.

| # | Idea | Chance | Value | Cost | Score | Status |
|---|---|---|---|---|---|---|
| 1 | **Kummer structure of conic six-sets.** Six grid points on a smooth conic make six cell lines tangent to a conic, so the six-square K3 is a Kummer surface of a genus-2 Jacobian. Find all such six-sets, the genus-2 curves, whether the Jacobians split / have CM, and which seven-square surfaces inherit structure. | 5 | 5 | 2 | 12.5 | **executed, main result** (see REPORT.md) |
| 2 | **Product-quotient structure** (grew out of 1): for the one seven-square configuration where the seventh line passes through three nodes of a Kummer six-set, the seventh branch curve pulls back to translates of two complementary elliptic curves, so the surface is a quotient of a product of two curves. Consequences for curves of genus <= 1 and for rational points. | 4 | 5 | 3 | 6.7 | **executed** (see REPORT.md) |
| 3 | **B3 / Deligne-Mostow claim** (recorded as unverified in the owner's earlier squares attack): check whether `(m,a,b) -> (m+a, m-a, b)` makes the cell arrangement B3, and whether any uniform Kummer cover of the arrangement is a ball quotient. | 5 | 2 | 1 | 10 | **executed: refuted** (see REPORT.md) |
| 4 | **Frobenius traces of the double sextics** `y^2 = product of six cell forms`: every `H^2_tr(X_k)` is the sum of the transcendental parts of these double planes (and double octics for k >= 8). Exact point counts over many `F_p` detect which pieces are CM (singular K3), giving Picard numbers and a modular description, and a consistency check of idea 2. | 4 | 3 | 2 | 6 | executed for the pieces needed by ideas 1-2 |
| 5 | **The known example as a point.** Its configuration releases `(-1,0)` and `(-1,1)`. Lines and tangent conics through it were exhausted by the owner's earlier attack; what is left cheaply is whether any Kummer/CM structure of ideas 1-4 reaches it. | 3 | 3 | 1 | 9 | executed (negative: no conic six-set inside its seven cells) |
| 6 | Hecke translates: infinitely many elliptic curves in the CM abelian surface of idea 1 give infinitely many genus-0/1 curves on the six-square K3; test which lift to seven squares. | 2 | 4 | 3 | 2.7 | superseded by idea 2 for the one configuration where it can work; open elsewhere |
| 7 | Orbifold fundamental group of the arrangement complement with weights 2: maps from orbifold curves of non-negative Euler characteristic. | 1 | 3 | 4 | 0.75 | killed: every algebraic curve gives such a map, so the group sees existence only through the same intersection-parity data the census already uses; no obstruction expected |
| 8 | Tropical model of the `(Z/2)^6`-cover over the Bergman fan of the grid matroid. | 1 | 2 | 3 | 0.7 | killed: tropical data of a curve is its intersection profile with the lines, which determines the lift genus but says nothing about realisability, the hard part |
| 9 | o-minimal / Pila-Wilkie counting. | 1 | 2 | 5 | 0.4 | killed: needs a transcendental uniformisation of the surface, which we do not have except in idea 2, where Faltings-type arguments are sharper |
| 10 | Finite-field census of rational parametrisations with Hensel lifting. | - | - | - | - | dropped: now its own track (`ff-census`) |
| 11 | Seven squares over a real quadratic field with descent to Q. | 2 | 2 | 3 | 1.3 | subsumed by idea 2 for its configuration (twists of the two curve factors); not pursued elsewhere |
| 12 | Twist / descent of the Michaud-Rodgers conics over `Q(sqrt 3)` (orchestrator's questions (a), (b)). **This track owns the twist/descent question**; `search/low-degree` keeps the square-class table per configuration. | 5 | 2 | 1 | 10 | **answered for curves over the two tangent conics**: the square class 3 of an antipodal pair is unavoidable on every configuration of >= 7 cells (REPORT.md section 4). Question (c) (analogous field per configuration) left to `search/low-degree` |
| 13 | Exact descent for rational hourglasses through the Weil-restriction structure of idea 2; search by twist class. | 3 | 5 | 3 | 5 | proposed (REPORT.md, Next 2) |
