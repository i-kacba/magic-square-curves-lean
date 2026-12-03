# Low-degree search, part 3: constructing on the surviving patterns

Track `search-lowdeg`, follow-up to `PART2.md` (refereed in `reviews/low-degree-part2/REPORT.md`; its
corrections are applied there). Configuration names from `surfaces/invariants/NAMES.md`.

## Outcome

No new curve and no new magic square were found. **No candidate was found.**

1. **Curves through `P_0 = (1:0:0)`** (the construction target set at wind-down; section 6). By Theorem 3
   of `seven/marks/PART3.md`, a rational place over `P_0` makes every relation constant trivial.
   - **Two counting lemmas** (written proofs, unrefereed):
     - **Lemma O:** a line through `P_0` meets the curve in `d` points, and `P_0` is one of them.
     - **Lemma O':** at a crossing point the odd set fixes the parity of the branch multiplicity and often
       the tangent cell, and the deltas must fit into the genus.
   - **Survivor systems excluded through `P_0`** (counts exact, `origin_bezout.py`):
     - `d = 1-3`: all of them (8 cubic systems by Theorem BC6);
     - `d = 4`: 369 of 411 (all 46 crossing-only, 323 of 365 two-free);
     - `d = 5`: 56 of 117;
     - `d = 6`: 89 of 426.

     The lemmas exclude none of the systems that section 1 realised exactly.
   - **Open in degree 4: 42 systems** (`7b` 16, `7d` 12, `7g` 10, `7a` 4). All have one shape: two
     places over one crossing point plus two free places. The exact systems with the `P_0` condition
     (`realise_survivors.py --origin`) do not finish over `Q` (one probe: over 1100 s). **Modulo 32003,
     30 of the 42 have unit ideal and 12 timed out** (`origin_d4.jsonl`). The modular results are
     evidence only, not proof.
   - **Closed through `P_0`:** lines, conics, cubics and genus-one quartics on seven and eight cells, apart
     from the degenerate coincidence lines.
2. **Realising the surviving patterns (task 1).** `realise_survivors.py` turns the 543 distinct survivor
   patterns of Theorem P into the exact polynomial systems of the branch census (Lemma BC3, imported
   read-only from `search/branch-census/systems.py`). It solves them in Singular over `Q`.
   - **Degree 1:** of 51 systems, 27 are the unit ideal. The 24 others are realised exactly by the
     coincidence lines `S = 0`, `D = 0`, `S = D`, `S = -D`, which are degenerate.
   - **Degree 2:** all 15 systems are the unit ideal. This agrees with Theorem K.
   - **Degree 3:** 92 of 117 systems were run in the root formulation: 56 unit, 14 non-empty and 22 timeouts
     at 60 s. The root formulation does not saturate away degenerate solutions, so a non-empty system is not
     yet a curve. Theorem BC6 of the branch census (plane formulation, every cubic pattern) already excludes
     all cubics, so degree 3 holds nothing new.
   - **Degree 4:** 24 of the 46 crossing-only systems were run, all timing out at
     110 s (16-20 unknowns).
   - **Degree 6:** trial systems (23-25 unknowns) timed out at 60 s; the trials were not kept as data.

   Status: computer algebra, exact where an ideal was decided. **Degrees 4-6 are open**: exact elimination
   in this formulation is out of reach in the time budget. The full degree-4 and degree-5 runs belong to the
   branch census, which lists them as running. The counting lemmas of item 1 close 161 of the degree-4
   systems even without `P_0` (table in section 6.3).
3. **Lemma T' (task 2a), the analogue of Lemma T in every degree.** At a rational place where a cell line
   is tangent to a smooth branch, the constant of every relation through that cell is an explicit
   second-order quantity of the curve (statement below). It agrees with Lemma T on all 3,186 ordered tangent
   pairs of the conic census. It shows that the constants at even places are not combinatorial: patterns
   with three or four free odd places cannot be excluded at the pattern level, only curve by curve. Status:
   written proof, unrefereed; check exact.
4. **Lifts with `Y^2 >= 0` (task 2b).** The only census record is the `7h` conic
   `657m^2 - 450mS + 49S^2 - 450mD + 226SD + 49D^2 = 0` (square zero; found by the referee of Theorem F, `reviews/ns-field/REPORT.md`).
   Theorem F does not cover it, but **Theorem P does**. Its two rational odd places at `t = 1, 1/9` lie over
   the crossing points `(1:2:-1)` and `(1:-1:2)`, which are on the different coincidence lines `S + 2D = 0`
   and `2S + D = 0`. Lemma F forces the classes `-1, 2, -2` with full rank 3, which is exactly its constant
   group. Status: computer algebra on top of the refereed Theorem P.
5. **Genus-one sextics (task 2c):** not advanced in this round. The S3 evidence and the open case S2 are as
   in `PART2.md` section 6.
6. **2-adic picture (task 3).** Theorem L of `seven/marks/PART2.md` (a non-degenerate board lifts
   2-adically iff `S/m, D/m` are in `8Z_2`, and 3-adically iff they are in `3Z_3`) is used as stated.
   - **Pattern level:** all four lines of Theorem P pass through `P_0 = (1:0:0)`, so the 2-adic condition
     excludes no surviving pattern. It acts on curves, not on patterns.
   - **Curve level:** `adic_filter.py` decides solubility of `F(1, 8s, 8d) = 0` in `Z_2` and of
     `F(1, 3s, 3d) = 0` in `Z_3`. Every one of the 24 census curves is 2-adically insoluble: the
     non-degenerate lines and conics of seven and eight cells, `Phi`, and the marks quintic. Only
     one of them is 3-adically soluble.
7. **Test curves.**
   - The marks track's quartic on `7g` **is `Phi` after `S -> -S`**, the curve of Theorem Q. It is not new.
   - The marks quintic on `7d` is rational with `B = 4` and constant group `{1, -1}`. Its four odd places
     lie over the four crossing points of the centre line `m = 0`, which are not on one coincidence line.
     Lemma F forces `-1`, as Theorem P predicts.
   - The six genus-one graphs of the hourglass track lie over the conics `2m^2 - 2SD = +-sqrt3 m(S - D)` and
     two analogous pairs over `Q(sqrt 3)`. `seven/hourglass/REPORT.md` matches them exactly with the two `7f`
     records over `Q(sqrt 3)` of this census. So they fall under Theorem K: a rational point lies on both
     conjugates, and that intersection is degenerate. This round adds no computation for them.
8. **PART2 corrections** after review, all applied:
   - Theorem P's scope: Q-rational odd places of the normalisation; `B = 0` vacuous; survivors are
     necessary conditions; raw versus orbit counts;
   - Proposition L: the smooth-point hypothesis;
   - the 253 S3 bases and the reduction caveats;
   - the conjugate-intersection check of Theorem K;
   - the circle records' missing relation, the four corner cells, of class `-1`;
   - the cell-line component degree and the scope of the twist-rank sum.

## 1. Realising the surviving patterns

**Set-up.** A survivor of Theorem P is a multiset of at most four odd places. A crossing place with odd
set `O` becomes a branch-census mask `O`, pinned at its crossing when `|O| >= 2`. A singleton crossing place
and a free place become unpinned singleton masks. This is a superset of the survivor condition, so a unit
ideal is conclusive. For each degree `d`, a survivor gives a system when it satisfies:
- (P1) parity;
- (P2) contact;
- (P3) delta.

Systems per degree, after removing duplicates over the three enumeration modes:

| `d` | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| systems | 51 | 15 | 117 | 411 | 117 | 426 |
| crossing-only among them | 38 | 0 | 94 | 46 | 94 | 46 |

**Results** (`real_d1.jsonl` to `real_d4.jsonl`, written by the root-formulation path of the script before it
gained the per-chart `verdict` field):

| `d` | run | unit ideal | non-empty | timeout |
|---|---:|---:|---:|---:|
| 1 | 51 | 27 | 24: the coincidence lines (degenerate) | 0 |
| 2 | 15 | 15 | 0 | 0 |
| 3 | 92 | 56 | 14 (root formulation; no cubic by Theorem BC6) | 22 |
| 4 | 24 crossing-only | 0 | 0 | 24 (110 s) |

The degree-1 rows are the validation: every non-empty system is realised by a degenerate coincidence line
through the survivor's crossing points. These lines are `S = 0`, `D = 0`, `S = D` and `S = -D`, as Theorem
P's survivors predict. The degree-2 result is
Theorem K again.

**Why degree `>= 4` is hard here.** The root formulation has one unknown per coefficient of the square roots
`q_c`: 16-20 unknowns in degree 4, 23-25 in degree 6. The equations are quadratic, and many survivors put
two places over one crossing point (singular curves). The branch census lists its own degree-4 and
degree-5 runs as still running. A cheaper route for the crossing-only survivors is
proposed under "Next".

## 2. Lemma T': constants at tangency places

**Lemma T'.** Let `F = 0` be a geometrically integral plane curve over `Q` of degree `e`, `T` a rational
smooth point of it at which the cell line `l_c` is tangent with contact order 2, and `grad F(T) = mu l_c`.
Let `Q` be any rational point of `l_c` other than `T`, and `n` a relation containing `c` whose other cells do
not vanish at `T`. Then

    kappa_n = -2 mu (Q^T Hess_F(T) Q) * prod_{c' in n, c' != c} l_c'(T)    in Q^*/Q^*2.

*Proof.* Near `T`, points of the curve are `X(s) = T + sQ + w(s)N` with `N` off `l_c` and `w = O(s^2)`.
Expanding `F(X(s)) = 0` to second order, using `grad F(T).Q = mu l_c(Q) = 0`, gives
`w = -s^2 Q^T H Q / (2 mu l_c(N)) + O(s^3)`. Hence `l_c(X(s)) = -s^2 Q^T H Q / (2 mu) + O(s^3)`. Its leading
coefficient times the values `l_c'(T)` is the constant of the relation (Lemma F at the place `s = 0`). The
class is independent of the scalings of `T`, `Q` and `F`: the exponents `2e - 4 + |n|`, `2` and `2` are even.
QED. *Status: written proof, unrefereed.* For a conic, `Hess = 2M` and the formula is Lemma T (checked by
`check_lemma_tprime.py` on all 3,186 ordered tangent pairs of the conic census, with no mismatch).

**Consequence for patterns with three or four free odd places.** The constants at tangency places depend
on the curve's second-order data at `T` (`mu` and `Q^T Hess_F(T) Q`), which the pattern does not fix. So
there is no pattern-level analogue of Theorem P for them. What remains is the
referee's observation that a single crossing place can still force a class (`PART2.md` section 3). Lemma T'
turns every rational tangency point of a candidate curve into a cheap exact test.

## 3. Lifts with `Y^2 >= 0`

Among the 91 seven-cell line and conic records, the referee of Theorem F (`reviews/ns-field/REPORT.md`)
found one lift with `Y^2 = 0`. It lies over the `7h` conic above. Its degree-eight components have
geometric genus one and four ordinary nodes. Theorem F says nothing about it (it is not negative). Theorem P
does. Places are given by the parameter `t` of the parametrisation recorded in that review:

| odd place | odd cells | image | crossing? | coincidence line |
|---|---|---|---|---|
| `t = 1` | `(-1,-1), (0,1)` | `(1:2:-1)` | yes | `S + 2D = 0` |
| `t = 1/9` | `(-1,-1), (1,0)` | `(1:-1:2)` | yes | `2S + D = 0` |
| `t = 49/369` | `(0,1)` | `(49:578:-49)` | no (free) | |
| `t = -1` | `(1,0)` | `(49:-49:578)` | no (free) | |

Two crossing places lie on different coincidence lines and there are two free places, so the record is in
the scope of Theorem P. Lemma F forces `{-1, 2, -2}` with forced rank 3 = `dim N`, which is the whole
constant group (`patterns.analyse`). The general question is still open: are there lifts with `Y^2 >= 0`
that escape both theorems? For that, Theorem P needs at most two free places and rational crossings, and
Theorem F needs `Y^2 < 0`.

## 4. Test curves from other tracks

`test_curves.py` analyses a plane curve against a cell set in the function field: geometric genus, odd
places with images, `B`, and every relation constant via principal half-divisors. The 2-torsion issue on
curves of positive genus is handled as Theorem C1 requires.

| curve | configuration | genus | `B` | constant group | comment |
|---|---|---:|---:|---|---|
| marks quartic `m^4 - 8m^3S + ...` | `7g` | 1 | 0 | `{1, 2, 3, 6}` | equals `Phi(S -> -S)` (Theorem Q); not new |
| marks quintic `m(m+S)^4 - 2D^2(...) + D^4(5m + 4S)` | `7d` | 0 | 4 | `{1, -1}` | odd places over the four crossing points of `m = 0`; Lemma F forces `-1` |
| hourglass `Q_A, Q_B, Q_C` (six conics over `Q(sqrt 3)`) | `7f` | 0 | 4 | constants `2 +- sqrt3`, `sqrt3` over `Q(sqrt 3)` | from `seven/hourglass/REPORT.md`, not recomputed; the two `7f` census records over `Q(sqrt 3)` |

## 5. The 2-adic filter

By Theorem L of `seven/marks/PART2.md` (written proof, independently refereed), a rational point gives a non-degenerate board
2-adically (3-adically) iff `S/m, D/m` are in `8Z_2` (`3Z_3`). A board-carrying curve `F = 0` therefore
needs `F(1, 8s, 8d) = 0` soluble in `Z_2^2` and `F(1, 3s, 3d) = 0` in `Z_3^2`; in particular
`24 | F(1, 0, 0)`.
- **Patterns.** The four lines of Theorem P all pass through `P_0 = (1:0:0)`. A curve realising a survivor
  pattern can therefore pass 2-adically close to `P_0` without contradiction, so no survivor is excluded at
  the pattern level. The filter is a curve-level test, to run on every curve a realisation produces. The
  extreme case, a curve through `P_0` itself, passes both filters automatically (section 6).
- **Curves.** `adic_filter.py` decides solubility by lifting digit by digit (insoluble: no solution modulo
  `p^k`; soluble: a Hensel certificate). On the 24 census curves (non-degenerate lines and conics
  with seven or eight cells, `Phi`, the marks quintic), all are 2-adically insoluble and 23 are also
  3-adically insoluble. `F(1, 0, 0)` is never divisible by 24.

## 6. Curves through `P_0 = (1:0:0)`

At `P_0` every cell equals `m`. So at a rational place over `P_0`, Lemma F (in the form of Lemma F' of
`seven/marks/PART3.md`) gives `kappa_n = m^|n|`, which is trivial. By Theorem 3 of that report, every
component of the lift is then defined over `Q`, with a rational point over `P_0`. Such a curve also passes
both local filters of section 5. By Theorem P, if it has at most two free places, its pattern is a
survivor. **What remains is the genus.**

### 6.1 Closed by the censuses

No curve of the following kinds with a lift of genus at most one on a seven- or eight-cell surface passes
through `P_0`, except the degenerate coincidence lines `S = 0`, `D = 0`, `S = +-D`:
- **lines and smooth conics over `Q`:** the censuses of `REPORT.md` are complete. Every record has
  `F(1, 0, 0) != 0`; the smallest absolute value is 1 (`adic_filter.json`). The board group `D4` acts on
  `(S, D)` only, so it fixes `P_0`, and no image of a record passes through `P_0` either.
- **cubics:** there are none (Theorem BC6).
- **quartics with elliptic normalisation:** these are `Phi` and its images under the board group
  (Theorem Q of `REPORT.md`, confirmed by Theorem BC7), and `Phi(1, 0, 0) = 1`.

Status: computer algebra on top of Theorems L, K and Q of `REPORT.md` (refereed) and Theorem BC6
(computer algebra, refereed).

### 6.2 Two counting lemmas for rational curves

**Local fact.** Let `P` be a place of the normalisation over a crossing point `p`, with multiplicity
`m_P`, and let `K` be the set of kept cells through `p`. Every line through `p` has order `m_P` at `P`, except
the tangent line, whose order is larger. So the odd set `O` at `P` satisfies one of:
- `m_P` is odd and `|K - O| <= 1`; if `|K - O| = 1`, the missing cell is the tangent;
- `m_P` is even and `|O| <= 1`; if `|O| = 1`, that cell is the tangent.

**Lemma O.** Let `C` be a plane curve of degree `d` through `P_0`, and `L != C` a line through `P_0` with
form `lam`. Then `1 + sum m_P <= d`, the sum taken over the odd places over crossing points of `L`.

*Proof.* The orders of `lam` over all places sum to `d`. A place over `P_0` gives at least 1, and a place
over `p` in `L` at least `m_P`. QED.

**Lemma O'.** Let `C` be rational of degree `d`. Then `sum_p delta_p <= (d - 1)(d - 2)/2`, where
`delta_p >= sum_P m_P(m_P - 1)/2 + sum_{P < P'} (m_P m_P' + [P and P' have the same tangent])` over the
places over `p`.

*Proof.* The standard lower bound for delta in terms of branch multiplicities and intersection numbers.
Two branches with a common tangent meet with multiplicity greater than `m_P m_P'`. QED.

*Status: written proofs, unrefereed.* Both lemmas hold for geometric places. So they also apply to the
irrational places over a crossing point, which `PATTERNS.md` lists as free places with two or more odd
cells; their point is where those cells meet. Free places with one odd cell carry no position and are
ignored.

`origin_bezout.py` tries every admissible multiplicity parity at every located place (`m_P = 1` or `2`;
larger values only increase both sides) and excludes a survivor system when no choice passes.

**Check.** The lemmas exclude none of the 24 degree-1 systems that are realised by coincidence lines,
and none of the degree-3 systems with non-empty ideals. Every degree-2 system they exclude has unit ideal.

### 6.3 Status per degree

Survivor systems of Theorem P that pass (P1)-(P3) (section 1):

| `d` | systems | closed without `P_0` | closed through `P_0` | open through `P_0` |
|---|---:|---|---|---|
| 1 | 51 | all; only the degenerate coincidence lines (exact) | all (Lemma O) | 0 |
| 2 | 15 | all (exact) | all | 0 |
| 3 | 117 | all (Theorem BC6) | all | 0 |
| 4 | 411 | 161 by Lemma O' | 369 (46 crossing-only, 323 two-free) | **42** (two-free; 30 unit modulo 32003) |
| 5 | 117 | none | 56 (crossing-only, Lemma O) | 61 |
| 6 | 426 | none | 89 (two-free) | 337 (left to the origin track) |

The open systems are listed in `origin_bezout.json`, under the key `open` of each degree.

**The 42 open systems in degree 4** (`7b` 16, `7d` 12, `7g` 10, `7a` 4) all have this shape:
- two places over one crossing point of a coincidence line, each odd for all kept cells through it or all
  but one (a node with smooth branches);
- two free places, either two single-cell places (15 systems) or a conjugate pair over another crossing
  point (27 systems).

`realise_survivors.py --origin` adds the place `t = z0` with `S(z0) = D(z0) = 0` and `m(z0) = 1`. This is
not a branch place, and the last equation fixes the global scale. (For `b = 2` it puts `z0 = 1`, which also
removes the residual `PGL_2`.) All degree-4 systems have four places, so `z0` is a new unknown (17
unknowns).

**Runs** (`origin_d4.jsonl`, all with the strategy `seq`; batch jobs of at most 20 minutes each):
- **Over `Q`:** the first open system (`7a`) did not finish in 1100 s.
- **Modulo 32003:** all 42 open systems were run.
  - 30 have unit ideal, each in 4-242 s.
  - 12 timed out (6 on `7b` at 180 s, 3 on `7d` and 3 on `7g` at 160 s); all of these have two single-cell free places.

*Status: computer algebra modulo one prime: evidence, not proof.* A unit ideal modulo `p` does not
exclude a solution over `Q` whose reduction falls into the saturated locus modulo `p`. Closing these
systems over `Q` needs exact runs longer than 20 minutes each, or a smaller system (see "State for
resumption").

**Uncovered cases.**
- Curves with three or four free places are outside Theorem P. For them, passing through `P_0` is the only
  route to trivial classes; they belong to the origin track (`search/origin`).
- Lemma T' adds nothing at `P_0`, which lies on no cell line.
- The known `B = 0` genus-one curve `Phi` and the `Y^2 = 0` conic of section 3 do not pass through `P_0`.

## Reproduce

| script | what | time |
|---|---|---|
| `SINGULAR=... .venv/bin/python -I search/low-degree/realise_survivors.py --degree d [--mode crossing_only] [--formulation root]` | survivor systems (reuses `search/branch-census`) | `d <= 2`: minutes; `d = 3`: over 25 min; `d >= 4`: see section 1 |
| `.venv/bin/python -I search/low-degree/check_lemma_tprime.py` | Lemma T' against Lemma T | seconds |
| `sage-python search/low-degree/test_curves.py` | the test curves of section 4 | under 1 min |
| `.venv/bin/python -I search/low-degree/adic_filter.py` | 2-/3-adic filter on the census curves | minutes |
| `.venv/bin/python -I search/low-degree/origin_bezout.py` | Lemmas O and O' on every survivor system, `d = 1..6` | seconds |
| `SINGULAR=... .venv/bin/python -I search/low-degree/realise_survivors.py --degree 4 --origin --mode two_free --only-patterns <file> [--char p] [--strategies seq] --timeout T` | systems through `P_0` (`origin_d4.jsonl`) | mod 32003: 4-242 s per system; over `Q`: over 1100 s |

## Statements for Lean

- Lemma T' for conics is the identity behind Lemma T (`ring`). In general it is a second-order Taylor
  identity: elementary but notationally heavy.
- `Phi(S -> -S)` equals the marks quartic: a `ring` identity.
- The local filter values `F(1, 0, 0) mod 24` and the insolubility certificates modulo `4` and `9` for `Phi`
  and the quintic: `decide`.

## State for resumption

**Complete.**
- PART2 referee corrections: applied (outcome item 8).
- Survivor realisation in degrees 1-3 (exact), and through `P_0` all of degrees 1-3 and 369 of 411 systems
  in degree 4 (Lemmas O and O'): section 6.3.
- Lemma T' with its check, the `Y^2 = 0` record, the test curves, and the local filter on the census
  curves: sections 2-5.

**Half done.**
- **Degree 4 through `P_0`:** 42 open systems, listed under `open` in
  `origin_bezout.json["4"]["through_P0"]`.
  - Modulo 32003, 30 have unit ideal and 12 time out (`origin_d4.jsonl`, complete for this list).
    Over `Q`, none is decided.
  - To rerun a system: `realise_survivors.py --degree 4 --origin --mode two_free --only-patterns <file of
    pattern texts> --char 0 --strategies seq --timeout T`.
  - Every batch finished; nothing is left mid-way.
- **Degrees 5 and 6 through `P_0`:** 61 and 337 open systems (same file). No exact runs; degree 6 is left
  to the origin track.
- **Without `P_0`:** the records `real_d3.jsonl` (92 of 117 systems run; BC6 settles the degree anyway)
  and `real_d4.jsonl` (24 crossing-only timeouts; superseded through `P_0` by Lemma O).
- **Not started:** sextics S2, exact S3.

**Next, ranked.**
1. **Close the 42 degree-4 systems over `Q`.** Either run them exactly with timeouts beyond 20 minutes
   (over `Q` one probe needed more than 1100 s), or reduce to a smaller system. Their shape is rigid: a node over a
   crossing point of a coincidence line, `P_0` on the same line, and the cell tangencies fixed by Lemma O'.
   With the node at `t = 0, oo` and `P_0` at `t = 1`, the remaining unknowns are a few quartic coefficients.
   Alternatively, use the row parametrisation: write `R_i = m + iS`. Where the side cells of row `i` have
   the same odd places, `(R_i + D)/(R_i - D) = h_i^2`, so `R_i/D = (h_i^2 + 1)/(h_i^2 - 1)`, and `P_0` gives
   `h_i = +-1`. Why first: this is the last open part of degree 4 through `P_0`, and it is small.
2. **Sharpen Lemma O' with the single-cell free places**, whose cell line and contact parity are known. It
   is cheap and may close part of degrees 5 and 6.
3. **Degrees 5 and 6 through `P_0`**, coordinated with the origin track's dual-plane runs.
4. Exact S3 (253 bases, one batch job each) and the S2 normal form (`PART2.md` section 6).
5. Lifts with `Y^2 >= 0` outside Theorems P and F: test the census lifts with three or four free places
   using Lemma T'.

**How to rerun.** See "Reproduce". Batch jobs can run from a self-contained copy of `realise_survivors.py`,
`patterns.json` and the branch-census modules (`arrangement.py`, `systems.py`, `configurations.json`),
with `Singular` on the path.
