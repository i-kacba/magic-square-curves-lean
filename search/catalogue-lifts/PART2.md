# Catalogue lifts, part 2: rational points on the lifts defined over Q

Track `catalogue-lifts` (Stage III), continuation, written at the wind-down of the attack. Status labels
as in the repository README; cells, board pictures and configuration names as in `REPORT.md` and
`surfaces/invariants/NAMES.md`.

## Outcome

**No new magic square.**

1. **The nine genus-7 lifts defined over Q carry no non-degenerate rational board** (task item 1;
   complete). These are the relation curves `012`, `021` on `7b`, `7d`, and `102` on `7a`, `7g`; each
   curve has three cell sets up to its stabiliser.
   - Each lift is an explicit `(Z/2)³`-cover `Y` of `P¹`, given by three equations `z_i² = l_{c_i}·l_{c_0}`.
   - Its seven quotients by index-2 subgroups are three conics (all with rational points), one genus-one
     quartic and three genus-two sextics.
   - In all nine cases the genus-one quotient has **no `Q₂`-point**. This is an exact Hensel
     computation, confirmed by an independent brute-force count modulo `2⁹`. So the smooth model of `Y`
     has no rational point, and every rational point of the preimage lies over a point of the relation
     curve where a cell vanishes.
   - The genus-one Jacobians also have rank exactly 0 (PARI `ellrank` bounds `[0, 0]`).
   - Theorem L's filter (`seven/marks/PART2.md`) fails for all three plane curves independently:
     `F(1, 0, 0) = 3`, so `F(1, 8s, 8d) ≡ 3 mod 8` has no 2-adic zero, and the curves have no rational
     place over `P₀ = (1 : 0 : 0)`.
   - Bremner's board lies on none of the three curves, nor on any of their images under the board group.
   - Point search on the base up to parameter height 1000 finds only the parameters `x = 0, ±1`. These
     lie over the triple point `(1:−1:0)` and are degenerate; they occur for `012` and `102`, and `021`
     has none.
   - Chabauty was not run because it is unnecessary: the curves have no `Q₂`-points.
   - *Status: written proof (exact finite 2-adic computation, Riemann–Hurwitz, genus rule C1), unrefereed.*
2. **Curves through Bremner's point (task item 2, started before the wind-down and stopped there; data
   kept).** The point is `B = (180625 : −41496 : 138600)`, with configuration `7b`. A lift through `B` is
   defined over Q.
   - **Lines.** Of the 25 lines through `B` and a special point, exactly four have genus ≤ 10, all of
     genus 5. They are the four exceptional directions of `prior/squares/` A2.
   - **Conics.** We tried 1815 incidence/tangency systems and found 730 smooth rational conics through
     `B`. Exactly 28 have genus ≤ 10, all of genus 5 (`k = 3`, `b = 6`): the prior attack's 28 conics
     tangent to four cell lines. The next genus is 13.
   - **Ranks.** On all 32 curves the Jacobian is isogenous to a product of quotients whose total rank
     exceeds the genus.
     - Each line has five elliptic quotients, of ranks 2 to 4 (total 10 to 14).
     - Each conic has three elliptic quotients, of ranks 1 to 5 (total 6 to 13 from them alone), plus a
       genus-two quotient of unknown rank.
     - So Chabauty does not apply, and the rational points are not determined.
   - **Point search.** Lines up to parameter height 10⁴, conics up to 3000. The only non-degenerate board
     found is Bremner's own; all other hits are degenerate.
   - *Status: computer algebra; complete only up to the stated heights.*
3. **Other curves.** In the catalogue (`REPORT.md`) the only lifts defined over Q of genus 2 to 10 on
   seven cells are the nine of item 1. The quartic `Γ_A2` and the quintics of `surfaces/quotients/` and
   `seven/marks/PART2.md`, and all curves of Theorem 1.4 there, fail Theorem L's filter
   (`F(1,0,0) ≢ 0 mod 8`), so they carry no non-degenerate seven-square board. Curves through `B` pass
   that filter automatically, since 24 divides `S` and `D` at `B` and `m` is odd there.
4. **Corrections to `REPORT.md`** (referee, `reviews/catalogue-lifts/REPORT.md`):
   - relation curve `102` is on `7a` and `7g`, not `7b`/`7d`;
   - the counts 127 / 239 refer to the computed curves over Q, and become 131 / 242 with the conjugate
     conics of the split member at `p = 1`;
   - the double-crossing exception to "every node ramifies";
   - the limitations of the number-field variant `lifts_nf.py`.
   All are applied in `REPORT.md`.

## 1. The genus-7 lifts of the relation curves

**The curves.** The relation curves are the rational plane quartics of `prior/heights/curves.json`.
They are parametrised as follows (`prior/heights/seven_marks.py`, part 4, homogenised; `genus7.py`
checks the parametrisations against the plane equations):

    012:  (m, S, D) = ((x²+u²)²,          3x⁴ − 6x²u² − u⁴,  4xu(x² − u²))
    021:  (m, S, D) = (4x²(x² − u²),      −3x⁴ + 6x²u² + u⁴, 4xu(x² − u²))
    102:  (m, S, D) = (5x⁴ − 2x²u² + u⁴,  3x⁴ − 6x²u² − u⁴,  8xu(x² − u²))

Each curve has one singular point, an ordinary triple point at a crossing of the arrangement, where cells
vanish. For `012` and `102` it is `(1:−1:0)`, with branches at `x = 0, ±1`; for `021` it is `(0:1:0)`.
None passes through `P₀ = (1:0:0)` (`F(1,0,0) = 3`).

**The lifts.** Take a seven-cell set `A` with `c_0 = (1,0)` and basis cells `c_1, c_2, c_3`. The other
cells of `A` are basis products times squares with square constants, so the components are defined over
`Q`. The lift is

    Y:  z_i² = l_{c_i}(x,u)·l_{c_0}(x,u),   i = 1, 2, 3,

a `(Z/2)³`-cover of `P¹` branched at seven geometric points: `x = 0, ±1` and the four roots of an
irreducible quartic. Its automorphism group contains the deck group `(Z/2)³`; further automorphisms
(lifts of base involutions) were not determined. Its seven quotients by index-2 subgroups are
`y² = κ·f(x, u)`, with `f` the odd part of a product of basis terms:

- three conics `y² = x(x − u)`, `x² − u²`, `x(x + u)`, of genus 0 and with rational points;
- the genus-one quartic below;
- three genus-two sextics.

The genera sum to 7.

| Curve | Config | Cells (`X` = square) | Basis `c_i` (`c_0` = (1,0)) | Genus-one quotient | Jacobian: conductor, torsion, rank | `Q₂`-points | Points with height ≤ 1000 |
|---|---|---|---|---|---|---|---|
| `012` | `7d` | `X.X/.XX/XXX` | `(0, 1)`, `(1, -1)`, `(-1, 0)` | `y² = -2·(-u^4 - 4u^2x^2 + x^4)` | 320, 2, 0 | none | x = -1, 0, 1 |
| `012` | `7b` | `X.X/XXX/XX.` | `(0, 1)`, `(-1, 1)`, `(1, -1)` | `y² = -2·(-u^4 + 2u^3x - 4u^2x^2 - 2ux^3 + x^4)` | 2752, 1, 0 | none | x = -1, 0, 1 |
| `012` | `7b` | `XXX/.XX/XX.` | `(-1, -1)`, `(0, 1)`, `(1, -1)` | `y² = -2·(-u^4 - 2u^3x - 4u^2x^2 + 2ux^3 + x^4)` | 2752, 1, 0 | none | x = -1, 0, 1 |
| `021` | `7d` | `X.X/.XX/XXX` | `(0, 1)`, `(0, 0)`, `(-1, 0)` | `y² = (-u^4 - 10u^2x^2 + 7x^4)` | 56, 2, 0 | none | none |
| `021` | `7b` | `X.X/XXX/XX.` | `(0, 1)`, `(-1, 1)`, `(0, 0)` | `y² = (-u^4 - 4u^3x - 10u^2x^2 + 4ux^3 + 7x^4)` | 304, 1, 0 | none | none |
| `021` | `7b` | `XXX/.XX/XX.` | `(-1, -1)`, `(0, 1)`, `(0, 0)` | `y² = (-u^4 + 4u^3x - 10u^2x^2 - 4ux^3 + 7x^4)` | 304, 1, 0 | none | none |
| `102` | `7g` | `XX./X.X/XXX` | `(-1, -1)`, `(1, -1)`, `(0, -1)` | `y² = 2·(u^4 + 8u^3x - 2u^2x^2 - 8ux^3 + 5x^4)` | 18112, 1, 0 | none | x = -1, 0, 1 |
| `102` | `7a` | `XX./XXX/.XX` | `(-1, -1)`, `(0, 0)`, `(1, -1)` | `y² = 2·(u^4 - 2u^2x^2 + 5x^4)` | 320, 2, 0 | none | x = -1, 0, 1 |
| `102` | `7g` | `XXX/X.X/.XX` | `(-1, -1)`, `(0, 1)`, `(1, -1)` | `y² = 2·(u^4 - 8u^3x - 2u^2x^2 + 8ux^3 + 5x^4)` | 18112, 1, 0 | none | x = -1, 0, 1 |

The rank column is exact: PARI `ellrank` returns matching bounds `[0, 0]`. The point search covers
primitive `(x : u)` with `|x|, u ≤ 1000` on the singular model of `Y`; the parameters found lie over the
triple point. The genus-two quotients and all other data (equations of `Y`, quotients, relation
constants) are in `genus7.json` and `genus7_points.json`. No rank was computed for the genus-two
quotients (not needed; see "State for resumption").

**Proof that there is no non-degenerate rational point.**

1. Let `C` be the genus-one quotient, with smooth projective model `y² = κ f(x, u)`. The quotient map
   `Y~ → C` of smooth projective curves over Q sends `Y~(Q)` into `C(Q)`.
2. For each of the nine lifts, `C(Q₂) = ∅`: no primitive `(x, u) ∈ Z₂²` makes `κ f(x, u)` a square in
   `Q₂`. Two independent checks:
   - `localsol.py`, by Hensel's lemma on residue classes;
   - a brute-force count: every primitive class modulo `2⁹` has `κf` of odd 2-adic valuation, or with
     unit part `≢ 1 mod 8`.

   Hence `Y~(Q) = ∅`.
3. Take a rational board on the relation curve whose seven `A`-cells are non-zero squares up to a common
   factor. It is a rational point of the preimage over a point where all `A`-cells are units.
4. If that point of the curve is smooth, it has a rational parameter and the preimage is étale there,
   so the board gives a point of `Y~(Q)`, which is impossible. Otherwise the point is the triple point,
   where cells vanish. ∎

## 2. Curves through Bremner's point (stopped at the wind-down)

`B = (180625 : −41496 : 138600)` has the seven square cells `A_B = 7b`:
`(−1,−1), (0,−1), (0,0), (0,1), (1,−1), (1,0), (1,1)`. Let a curve pass through `B` and be smooth there.
Then the component of the preimage containing the lift of `B` is Galois-stable, so the lift to `X_{A_B}`
is defined over Q, and its other rational points are exactly the further seven-square boards on that
curve.

**Lines** (`bremner_lines.py`, data `bremner_lines.json`, search height 10⁴). A special point is a
pairwise intersection of the nine cell lines and the four lines `S = 0`, `D = 0`, `S = ±D`; we take the
lines through `B` and each special point.

| Line | Through | Genus on `7b` | `(k, b)` | Elliptic quotients: ranks; torsion | Rational points, parameter height ≤ 10⁴ |
|---|---|---:|---|---|---|
| `336m − 625S − 625D = 0` | `(0:1:−1)` | 5 | (4, 5) | 3, 2, 3, 2, 4; 4, 8, 4, 8, 4 | `B`; `(0:1:−1)` (degenerate) |
| `5544m − 7225D = 0` | `(0:1:0)` | 5 | (4, 5) | 3, 3, 2, 2, 2; 4, 4, 4, 4, 4 | `B` |
| `138600m + 138600S − 139129D = 0` | `(1:−1:0)` | 5 | (4, 5) | 2, 2, 2, 2, 2; 4, 4, 8, 4, 4 | `B` |
| `41496m + 42025S − 41496D = 0` | `(1:0:1)` | 5 | (4, 5) | 2, 3, 2, 2, 2; 4, 8, 4, 4, 4 | `B`; `(1:0:1)` (degenerate) |

The other 21 lines have genus 17 (`k = 5`, `b = 6`) or 49 (`k = 6`, `b = 7`). On a genus-5 line the
five branch points have inertia elements summing to zero and spanning `(Z/2)⁴`. The quotients are ten
conics and five elliptic curves `y² = κ·(product of four branch forms)`, so `Jac(Y) ~ E₁ × … × E₅`, with
ranks from PARI `ellrank` (matching bounds).

**Conics** (`bremner_conics.py`, data `bremner_conics.json`; point search `bremner_search.py`, data
`bremner_search.json`, height 3000).
- **Conditions.** We take smooth conics over Q through `B` with four further conditions, each one of:
  through a triple point of `A_B` (4 points); through a double point of `A_B` (9 points, at most one per
  system); tangent to a cell line of `A_B` (7 lines). That gives 1815 systems.
- **Solving.** Tangency is the vanishing of the discriminant of the restriction. The tangency equations
  also hold on families of singular conics, which are removed by saturating with the determinant.
  Rational solutions come from Singular through Sage (zero-dimensional ideals over `Q`).
- **Genera.** The 730 smooth rational conics have genus 5 (28), 13 (54), 17 (73), 25 (98), 33 (231),
  41 (104), 49 (16) or 65 (126).
- **The genus-5 conics.** All 28 are tangent to four cell lines: the prior attack's 28 conics. Each has
  three conic quotients, three elliptic quotients (ranks 1 to 5) and one genus-two quotient.
- **Points.** The only non-degenerate board found is `B` itself, on one conic within the searched
  height; on the others `B`'s parameter has larger height. All other hits are degenerate.

## 3. Reproduction

From the repository root. `.venv` is the repository's Python and `sage-python` is Sage 10's Python.
Long jobs ran under the shared limiter with `nice -n 19`; the point searches ran remotely in under
15 minutes each.

| Command | What | Time |
|---|---|---|
| `.venv/bin/python -B search/catalogue-lifts/genus7.py` | §1 lifts, quotients, ranks; `genus7.json` | 1 min |
| `.venv/bin/python -B search/catalogue-lifts/genus7_points.py 1000` | §1 local solubility, point search, singular points; `genus7_points.json` | 6 min |
| `.venv/bin/python -B search/catalogue-lifts/part2_tables.py` | the §1 table | seconds |
| `.venv/bin/python -B search/catalogue-lifts/bremner_lines.py 10000` | §2 lines; `bremner_lines.json` | about 15 min |
| `sage-python -u search/catalogue-lifts/bremner_conics.py` (`RESUME=1` continues from `systems_done`) | §2 conics; `bremner_conics.json` | about 15 min |
| `.venv/bin/python -B search/catalogue-lifts/bremner_search.py 3000` | §2 conic point search; `bremner_search.json` | about 5 min |

Supporting modules:
- `localsol.py`: the Hensel test.
- `ratcurves.py`: shared routines (lift of a parametrised curve with PARI factorisation, quotient
  curves, genus-one quotients with `ellrank` and complete point sets in rank 0, board check, point
  search).

## Statements for Lean

1. For each of the nine genus-one quotients `y² = κ f(x, u)` of §1: no primitive `(x, u)` modulo `2⁹`
   makes `κ f(x, u)` a 2-adic square. This is a finite `decide`, or a short parity case analysis. For
   example, for `012` on `7d` the value `2(u⁴ + 4u²x² − x⁴)` has 2-adic valuation 1 or 3 on primitive
   pairs.
2. The three parametrisations satisfy the plane equations, and the basis identities
   `l_c·l_{c_0} = square·∏ (basis terms)` hold for the other cells (`ring`).
3. `F(1, 0, 0) = 3` for the three relation curves (`norm_num`).

## State for resumption

**Complete.**
- Item 1 (the nine genus-7 lifts): proved empty of non-degenerate rational points.
- The referee's corrections to `REPORT.md`.

**Half-done: item 2, curves through `B`.** The pointers below are exact.

- *Lines* (`bremner_lines.json`): all 25 lines through `B` and the special points are done. The four
  genus-5 lifts are searched to height 10⁴. Not done: lines through `B` and points that are not special
  (the remaining exceptional directions of `prior/squares/` A2 with `r = 5` have genus ≥ 17 there).
- *Conics* (`bremner_conics.json`, `systems_done = 1815`, `max_double_points = 1`): complete for at
  most one double point. Not done:
  - systems with two double points (`MAXDP=2`, 1980 more systems; `RESUME=1` does not apply because the
    system order changes with `MAXDP`, so rerun from scratch);
  - tangency at a crossing point;
  - conics through `B` with five conditions of which one is a crossing on a released line.
- *Other sources:* `extra_curves.json` lists the quotients-track and marks-track curves. Their lifts were
  computed for two of them only, into a private cache, with `LIFTS_EXTRA=extra_curves.json` for
  `run_catalogue.py`. All of these curves fail Theorem L, so they cannot carry boards; this is
  bookkeeping only.

**What a Chabauty run would need** (for the 32 genus-5 curves through `B`; not needed for item 1):
- The rank of every quotient whose rank could be below its genus. Here the elliptic quotients already
  have rank ≥ 1, so the useful pieces are:
  - (a) the genus-two quotient of each conic (rank unknown);
  - (b) the Prym-type pieces of each genus-5 line, which are all elliptic of rank ≥ 2, so elliptic
    Chabauty must go to a number field.
- For (a): a 2-descent on genus-two Jacobians, which is not available in PARI 2.19 or Sage 10.10 here
  (Magma's `RankBound`/`TwoSelmerGroup` is the standard tool), followed by Coleman integration. Sage has
  `coleman_integrals_on_basis` for hyperelliptic curves over `Q_p`. With rank ≤ 1 on a genus-two quotient
  this would determine the rational points of that quotient, and hence the candidate `t`-values on the
  genus-5 curve.
- For (b): elliptic Chabauty over the field of definition of a branch point (degree 2 or 4), after a
  covering collection by the five 2-coverings. This is standard in Magma, not available here.

**What I would do next, and why.** The curves through `B` are the only ones found so far that pass the
2-adic filter with lifts over Q. The cheapest decisive step is the genus-two quotients of the 28
conics: compute their 2-Selmer ranks where a tool exists, or try the Sage Coleman route on any with a
small rank lower bound and few known points.
