# Stage V: a general method for low-genus curves on Kummer covers of arrangements

Track `general-method`. Two notes:
- [`FRAMEWORK.md`](FRAMEWORK.md): the general framework;
- [`CUBES.md`](CUBES.md): the test case, the fourfold of 3×3 semi-magic squares of cubes.

Scripts in `scripts/`, data in `data/`, Lean proposals in `lean/`. Status labels as in the repository
README.

## Outcome

1. **The three tools of the squares project hold for every exponent `d`, dimension `n` and
   arrangement.** The exception is the negative-curve principle in dimension `n ≥ 3`.
   - *Genus criterion* (Theorem 2.1, Corollary 2.2): components, branch points and genus for every
     `d`, plus the complete list of signatures giving genus 0 or 1. For `d = 3`: genus 0 needs exactly
     2 branch points (or none), genus 1 exactly 3.
   - *Obstruction classes* (Proposition 3.2): `κ` with values in `k*/k*^d`. This holds also when
     `μ_d ⊄ k`: for `d = 3` over `Q` there is exactly one rational component when `κ = 1`, and the real
     place never obstructs.
   - *Families* (Proposition 3.4): in a family of curves, the members with trivial obstruction are the
     rational points of a smaller Kummer cover of the parameter space.
   - *Constants at flats* (Lemma 3.5): at a rational place over a point of the arrangement, `κ` is a
     product of maximal minors. This generalises Lemma F of the squares; unimodular arrangements with
     odd `d` give no such obstruction.
   - *Eigen-decomposition* (Propositions 4.2, 4.4, Theorem 4.3): the cohomology splits into pieces
     indexed by exponent vectors, each attached to the sub-arrangement on its support. Non-resonant
     pieces live in the middle degree. `h^{n,0}` of each piece is given by adjoint polynomials at the
     dense flats; checked exactly: `p_g` = 7, 31, 111 for squares, 114 for cubes.
   - *Negative curves* (Theorem 5.1): Theorem F holds verbatim for every `d` when `n = 2`, with the
     field of `NS`. The arrangement's contribution to that field is given by maximal minors
     (Proposition 5.2).
   - **What does not generalise** (§5.3): for `n ≥ 3` there is no intersection form on curves, and
     rigidity does not bound fields. Curves of genus ≤ 1 found on the cube fourfold have fields
     (`Q(√3)`, `Q(√5)`, `Q(√21)`, `Q(∛2)`, …) that no single field of the form `Q(ζ_3)(Γ^{1/3})`
     contains. What survives is the plane-by-plane form of Theorem 5.1, and Proposition 3.4 for
     families.
2. **The cube fourfold** is the `(Z/3)^8`-cover of `P^4` along the graphic arrangement of `K_{3,3}`,
   with `ω = O(3)`.
   - The arrangement is unimodular. It has 9 dense rectangle lines and 6 dense `K_{2,3}`-points.
   - Along 81 elliptic curves the singularities are canonical. The 54 points over the `K_{2,3}`-points
     are **log canonical, not canonical**.
   - **`p_g = 114`, not 161.** Two independent exact computations agree: the adjoint formula, and a
     rank of 47 at the 54 points.
   - It is of general type, with `vol ≥ 6075`.
3. **Theorem L3 (lines).**
   - There are 27 families of lines with lifts of genus ≤ 1; exactly one is non-degenerate.
   - That one is the Latin family. It lies in the zero-sum hyperplane, and its obstruction vanishes
     exactly on the Fermat cubic's rational points.
   - **No line carries a semi-magic square of nine distinct non-zero rational cubes (any signs) on a
     lift of genus ≤ 1.** The same holds over `Q(ζ_3)`.
   - Over `Q(√±2)`, `Q(√±5)`, `Q(√±6)`, … there are infinitely many such squares, with an exact
     example over `Q(√−2)`.
4. **Theorem K3 (smooth conics).** There are 63 orbits; exactly two are non-degenerate. Both are
   isolated genus-one conics over `Q` with a fixed cell ratio 2, so the obstruction class is `2`.
5. **Known curves of the earlier cube attack recomputed** with the general criterion (table in
   `CUBES.md` §5). New: the elliptic curve through six flex tangents has components defined over
   exactly `Q(ζ_9)`.
6. **The comparison questions** (`CUBES.md` §6).
   - *Squares.* The framework explains the non-trivial classes of curves assembled from rational places
     over crossing points. Those classes are products of grid determinants, a mechanism specific to
     non-unimodular arrangements with even exponent; it is 2-adic. It does not explain the other cases.
     The rest is reformulated as a lattice problem: `κ = 1` iff the class lies in
     `⊕_{a∈N} NS_a^{Gal}`.
   - *Cubes.* Curves with trivial class exist over `Q`, but no non-degenerate rational point is known
     on any of them. Each is blocked by a global fact or by its base curve: Euler's theorem on the
     zero-sum hyperplane, a pointless base conic, or degeneracy.
   - Trivial classes with points occur over number fields and on twists.

No semi-magic square of nine distinct positive cubes was found (none was searched for directly).

## Claims and status

| Claim | Where | Status |
|---|---|---|
| Lemma 1.1 (complete intersection, normality, singular locus, `ω_X`) | FRAMEWORK §1 | written proof, unrefereed |
| Theorem 2.1, Corollary 2.2 (genus criterion for all `d`; signature list) | FRAMEWORK §2 | written proof, unrefereed |
| Lemma 3.1, Proposition 3.2 (obstruction map, components, rational points, real place) | FRAMEWORK §3 | written proof, unrefereed |
| Proposition 3.4 (trivial-obstruction locus of a family is a Kummer cover) | FRAMEWORK §3 | written proof, unrefereed |
| Lemma 3.5 (constants at flats = maximal minors) | FRAMEWORK §3 | written proof, unrefereed |
| Lemma 4.1, Proposition 4.2 (decomposition into pieces) | FRAMEWORK §4 | written proof, unrefereed |
| Theorem 4.3 (non-resonant pieces in the middle degree) | FRAMEWORK §4 | proof by citation (Cohen–Dimca–Orlik), unrefereed |
| Proposition 4.4 (`h^{n,0}` per piece) | FRAMEWORK §4 | written proof sketch, unrefereed; computer algebra checks (squares 7/31/111; cubes 114 two ways) |
| Theorem 5.1 (negative curves, `n = 2`, any `d`) | FRAMEWORK §5 | written proof, unrefereed (the proof of the refereed Theorem F) |
| Proposition 5.2 (fields from minors) | FRAMEWORK §5 | written proof, unrefereed |
| §5.3: no Kummer-field principle for the cube fourfold | FRAMEWORK §5.3 | written proof of the field-theoretic step; input fields are unrefereed results of the earlier attack |
| Cube fourfold: arrangement, flats, unimodularity, singularities | CUBES §1 | written proof, unrefereed |
| `p_g = 114` | CUBES §1.3 | computer algebra (exact, two independent methods) plus written argument |
| General type, `vol ≥ 6075` | CUBES §1.3 | written proof, unrefereed |
| Lemma Z (zero-sum hyperplane has only degenerate rational points) | CUBES §1.1 | written proof from Euler's theorem |
| Theorem L3 (lines) | CUBES §3 | computer algebra (exact enumeration) plus written proof, unrefereed |
| Fermat-cubic ranks over `Q`, `Q(ζ_3)` and the twists by squarefree `D ∈ [−30, 30]` | CUBES §3 | computer algebra (Sage) |
| Theorem K3 (conics) | CUBES §4 | computer algebra (exact enumeration; modular search confirmed in exact arithmetic) plus written proof, unrefereed |
| Recomputed known curves; `Q(ζ_9)` for the flex example | CUBES §5 | written proof plus computer algebra, unrefereed |
| Answers to the comparison questions | CUBES §6 | analysis; no new theorem on the squares question |

Literature checked:
- multimagie.com, *Magic squares of cubes*: the 3×3 semi-magic cube problem is listed as open; no 3×3
  example with signed entries is recorded there.
- Standard sources for the cohomology of rank-one local systems on arrangement complements and for
  abelian covers (FRAMEWORK, References).

No novelty is claimed for any statement. In particular, the identity of Theorem L3(f), which builds
additive grids of cubes from two points of the Fermat cubic, may well be classical. It was not searched
for.

## Reproduction

From the repository root:
- `.venv` is the repository Python;
- `sage` is the project's Sage 10.10 (see `tools/`).

All scripts are exact and single-threaded.

| command | output | time |
|---|---|---|
| `.venv/bin/python general/scripts/cube_lines.py` | `general/data/cube_lines.json`, line table | 30 s |
| `.venv/bin/python general/scripts/cube_conics.py --exact` | `general/data/cube_conics.json` (without `--exact`: pruning modulo `2^31 − 1`, same result) | 16 min exact, 2 min modular |
| `.venv/bin/python general/scripts/eigen_pieces.py` | `general/data/eigen_pieces.json` (`p_g` per configuration) | 20 s |
| `sage general/scripts/cube_pg_check.sage` | rank 47, `p_g = 114` | 10 s |
| `sage general/scripts/latin_family.sage` | Latin family identities, ranks, `Q(√−2)` example | 15 s |
| `.venv/bin/python general/scripts/known_curves.py` | Kummer data of the known curves and of K1, K2 | 5 s |

## Statements for Lean

`general/lean/LatinFamily.lean.draft` (not built; for the Lean track):
- `latinLine_additive` and `latinLine_diag_sum`: the Latin grid is additive and has zero magic sum.
  These are ring identities.
- `latinRoots_additive`: the root grid from two Fermat points is additive modulo the Fermat
  equations, with explicit `linear_combination` certificates.
- `rat_cube_sum_eq_zero` and `zero_sum_grid_has_zero`: Lemma Z, from Mathlib's
  `fermatLastTheoremThree`. The first proof is left as a documented `sorry` in the draft.

Finite statements that could follow:
- the count `156 − 42 = 114` of characters carrying 4-forms (a finite enumeration over `{0,1,2}^9`);
- for the line theorem, the 27 colourings and the exactness and degeneracy identities on their
  solution spaces (each a finite linear-algebra fact over `Q`).

## Next (ordered by expected value)

1. **Referee** Theorem 2.1 / Corollary 2.2, Proposition 3.2, Proposition 3.4, Lemma 3.5, Theorems L3
   and K3, and Propositions C1 and C2, by an agent of another model family. L3 and K3 are cheap to
   re-derive independently: different code, e.g. direct parametrisation of lines and conics instead of
   the six-point model.
2. **Squares, the open half of the main question.** Every non-degenerate negative curve of genus ≤ 1
   over `Q` has its class in `⊕_{a∈N} NS_a^{Gal}` (CUBES §6). Proposition G1 of `surfaces/picard/`
   treats `K·Y ≤ 4`. Extend it to the Theorem-F band `−2 − K·Y ≤ Y² ≤ −1`, `K·Y ≤ 447`:
   - this is a short-vector problem in the negative-definite `K^⊥` for each degree;
   - prune with Lemma 3.5 and Theorem P.

   If no non-degenerate class survives, the negative half of "κ is never trivial" is proved.
3. **Squares, families on the K3 and Enriques quotients.** These carry moving families of genus ≤ 1
   curves (fibrations). Apply Proposition 3.4: for each fibration pulled back to a seven-square surface,
   compute the Kummer cover of the base that parametrises trivial obstruction, and its genus and rank.
   This is the one place on the squares side where the obstruction is not a constant.
4. **Cubes, degree 3 and 4 in the base.** Extend the six-point reduction to rational cubics and quartics
   with `B ≤ 3`. The restricted forms are no longer linear in the points, so this is a polynomial
   system. It is the natural continuation of L3 and K3 and overlaps the earlier finite-field censuses.
5. **Cubes over `Q(∛2)`.** Compute the rank of `x³ + y³ = z³` over `Q(∛2)`. If it is positive, the
   conics K1 and K2 give infinitely many semi-magic squares of nine distinct non-zero cubes over a cubic
   field with non-zero magic sum. This was not run: I stopped my own job to respect the one-job rule.
6. **Lean:** port `LatinFamily.lean.draft`.

## Blockers

None. One computation was not run: the rank over `Q(∛2)` (Next 5).
