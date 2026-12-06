# Curves through seeds, part 2: quartics at other seeds, and degree 5 through `P0`

Track `origin`, continuation of [`REPORT.md`](REPORT.md) (items 1 and 2 of its "State for resumption").
Notation, lemmas O1–O4 and the three quartics `Ω`, `Ω₂`, `Ω₃` are those of `REPORT.md`. A *seed* is a
rational point of the plane, off the cell lines, at which the kept cells are squares up to one common
factor; a curve over `Q` with a rational place over a seed has trivial classes (Theorem 3′ of
`seven/marks/PART4.md`).

## Outcome

1. **The known board is on no quartic of the prize shape (Theorem S1, complete).** On `7b`, with the seed
   `(180625 : −41496 : −138600)`, all 160 degree-4 pattern systems that pass Lemmas O1 and O2 are the unit
   ideal over `Q`. So no plane quartic over `Q` with a rational place over the known board has a lift of
   genus at most one.
2. **Quartics passing twice through two crossing points ("two-line shape"), whatever the seed (§B.2–B.4).**
   A system with a seed moving on the line `S = 0` only says that the curve meets that line, so it finds
   every quartic with the pattern (with the one exception stated in §B.1). Of the 354 such patterns that pass O1 and O2: the 19 with two
   triple masks are all settled (13 empty, 6 non-empty); of the 107 with a triple and a pair, 39 are
   settled (35 empty, 4 non-empty) and 68 are undecided; of the 186 with two pairs, 39 are settled (38
   empty, 1 non-empty) and 147 are undecided; of the 42 with both crossings on `S = 0`, run with the seed
   line `D = 0`, 23 are settled (22 empty, 1 non-empty) and 19 are undecided. Every non-empty system is
   zero-dimensional and was decomposed completely.
   The curves found:

   | curve | configuration | the two crossings (each visited twice) | through `P0` | classes | lift |
   |---|---|---|---|---|---|
   | `Ω` | `7a` | diagonal triple, antidiagonal triple | yes | trivial | genus 1 over `Q`; conductor 48, rank 0 |
   | `Ω₂` | `7e` | triple `j = 0`, triple `i = 1` | yes | trivial | genus 1 over `Q`; conductor 24, rank 0 |
   | `Ω₃` | `7c` | antidiagonal triple, pair `(0,0),(1,1)` | yes | trivial | genus 1 over `Q`; conductor 64, rank 0 |
   | `Ω₄` | `7h` | triple `j = 1`, triple `i = 1` | **no** | **trivial** | genus 1 over `Q`; Jacobian of conductor 15, rank 0; no rational point found |
   | `Ψ₁` | `7e` | antidiagonal triple, triple `i = 1` | no | 3 | genus 1, components only over `Q(√3)` |
   | `Ψ₂` | `7e` | triple `j = 0`, triple `i = 1` (the pattern of `Ω₂`) | no | 2 | genus 1, components only over `Q(√2)` |
   | `Ψ₃` | `7c` | antidiagonal triple, pair `(−1,1),(1,1)` | no | −2 | genus 1, components only over `Q(√−2)` |

   The other non-empty systems are conics of the conic census covered twice (on `7a`, `7b`, `7f`, `7h`), not
   birational quartics.

   **No curve has a lift of genus at most one and positive rank.** Besides `Ω`, `Ω₂`, `Ω₃` there is one more
   quartic with trivial classes: `Ω₄` on `7h`, not through `P0`; its lift is a torsor under the elliptic
   curve of conductor 15 (`[1, 1, 1, −10, −10]`, torsion of order 8, rank 0), so each of its 16
   components carries at most eight rational points, and none was found. On no curve found is there a seed on `S = 0` or `D = 0` other than
   `P0`.
3. **Degree 5 through `P0` (§A): only partly settled.** Of the 76 pattern systems left by Lemma O1, the 14
   with three odd places come out empty with `modStd` (Theorem A1; not certified over `Q`). The 62 with four odd places are **undecided**: the two
   formulations of `REPORT.md` do not finish them, and the new variant was tried on four of them with a
   90 s limit without result. No quintic was found.
4. **Method.** The seeded systems are solved with a modular standard basis (Singular `modStd`, one
   process, `--cpus=1`) after an up-front Rabinowitsch equation; this is 10 to 100 times faster than
   the direct computation used in `REPORT.md`. For these inhomogeneous systems `modStd` certifies a
   non-unit result (the system is not empty) but not a unit result. So "empty" in this part means: unit
   ideal by `modStd`, strong evidence without a certificate over `Q` (see the note on `modStd` in the
   status section). All counts below are from single-process runs.

No new magic square with seven square entries was found, and nothing of the prize shape.

## A. Degree 5 through `P0`

The 76 pattern orbits left by Lemma O1 (`REPORT.md` §3; O2 and O4 do not apply in degree 5) are all of
one kind: every pinned place lies over a triple point of one of the four lines `S = 0`, `D = 0`, `S = ±D`
through `P0`; 14 have three places (the patterns of those lines themselves) and 62 have four (one mask of
the line split into two places). For such patterns both formulations of `REPORT.md` §4 carry a large
component of maps of degree 5 onto the line, and neither finished a system within the limits tried over
`Q` (25 to 120 s); modulo a prime the root formulation settles only the three-place ones. The variant `origin_roots.py --rab` avoids that component: for each coefficient `λ_k` of the
linear form of the line along the curve it computes the standard basis of the root ideal with the
Rabinowitsch equation `1 − T·(differences of the places)·λ_k` (five ideals per system; `modStd`). The
image lies in the line iff all `λ_k` vanish, so the pattern has no curve iff all five are the unit ideal.

| degree | configuration | pattern orbits | O1 | unit ideal by `modStd` | non-empty | not settled |
|---:|---|---:|---:|---:|---:|---:|
| 5 | `7a` | 98 | 91 | 2 | 0 | 5 |
| 5 | `7b` | 253 | 239 | 2 | 0 | 12 |
| 5 | `7c` | 139 | 132 | 1 | 0 | 6 |
| 5 | `7d` | 126 | 115 | 2 | 0 | 9 |
| 5 | `7e` | 207 | 194 | 2 | 0 | 11 |
| 5 | `7f` | 69 | 61 | 2 | 0 | 6 |
| 5 | `7g` | 114 | 105 | 2 | 0 | 7 |
| 5 | `7h` | 89 | 82 | 1 | 0 | 6 |
| **5** | **all** | 1,095 | 1,019 | 14 | 0 | 62 |

*Status: computer algebra / numerics only. The unit ideals are verdicts of `modStd`: for these
inhomogeneous systems that is strong evidence, not a certificate over `Q`.* The 14 systems
took 10 s to 150 s each (single process). The 62 open ones are listed in `census_origin.json`
(`7x_d5`, key `not_empty_or_not_settled`); resume with
`python search/origin/origin_roots.py --degree 5 --rab --b 4 --out RAW5 --timeout 600`.

**Theorem A1 (degree 5, three odd places).** No plane quintic over `Q` with a rational place over `P0` and
exactly three odd places has a lift of genus at most one on a seven-square surface. *Proof:* Lemma O1
leaves 14 patterns with three places, and all 14 systems are empty. ∎ *Status: computer algebra / numerics
only, on top of Lemma O1 (written proof, unrefereed).* Quintics with four odd places: see the table; the
elliptic normalisation does not occur in odd degree.

## B. Quartics at other seeds

### B.1 The formulation with leading coefficients (`origin_seeds.py`)

Put the rational place over the seed `s` at `t = ∞`. Then every kept cell restricts to
`F_c = l_c(s)·H_c·q_c²` with `H_c`, `q_c` monic as in `REPORT.md` §1, and the first two branch places are put
at `t = 0, 1`. Unknowns: the other places, the coefficients of the `q_c`, and for a seed moving on a line
its parameter `z`:

| seed | point | leading coefficient `l_c(s)` |
|---|---|---|
| `S0` | `(1 : 0 : z)` | `1 + jz` |
| `D0` | `(1 : z : 0)` | `1 + iz` |
| `bremner` | `(180625 : −41496 : −138600)` (the known board on the canonical `7b`) | the seven squares `289², 565², 425², 205², 527², 373², 23²` |

Equations: the coefficients of `Σ r_c F_c` for the four linear relations among the kept cell forms, and
`1 − T·(differences of the places)·(leading coefficients)`. If the standard basis over `Q` is `{1}`, no
curve has the pattern with that seed. Otherwise the ideal is saturated by the `3 × 3` minors of the
coefficients of `(m, S, D)` (image not a line), decomposed into primes over `Q`, and for each prime the
script prints the minimal polynomial of `z` and the factorised plane equation of the image. The run with
seed `P0` reproduces the systems of `REPORT.md` (8, 4, 4 points on `Ω`, `Ω₂`, `Ω₃`).

**What a moving seed means.** With `z` free, the system says only that the curve meets the line `S = 0` at
the marked place, off the kept cell lines. Every plane quartic meets that line. So **the `S0` system of a
pattern finds every quartic with that pattern**, once for each of its intersection points with the line
(`z` is their coordinate), except a quartic all of whose intersections with `S = 0` lie on kept cell lines.
Whether an intersection point is a seed (`1 − z`, `1`, `1 + z` squares up to a common factor) is an
arithmetic question asked afterwards; so is the question whether the curve has trivial classes, which is
answered directly from a parametrisation. The count of `REPORT.md` §2 becomes: three parameters, four
conditions (excess 1) for two triple masks and two cells outside the masks.

**Patterns.** The degree-4 patterns `(X, X, Y, Y)` with two different pinned masks (the curve passes twice
through each of two crossing points) that pass Lemmas O1 and O2: 354 orbits on the eight configurations
(21 with two triples, 117 with a triple and a pair, 216 with two pairs). Lemma O1 is legitimate here
because only curves through a seed with a rational place are wanted, and those have trivial classes. For
the seed line `S = 0`, a pattern with both crossings on that line has no curve through a further point of
the line (Bezout: `2 + 2 + 1 > 4`): 42 patterns; they were run with the seed line `D = 0` instead
(`--seed D0 --complement-of S0`).

### B.2 The census

Seed moving on `S = 0` (`TT`, `TP`, `PP` = two triples, a triple and a pair, two pairs):

| configuration | shape | patterns | excluded (crossings on the line) | unit ideal by `modStd` | non-empty | undecided | of the undecided: empty mod p |
|---|---|---:|---:|---:|---:|---:|---:|
| `7a` | TT | 5 | 1 | 3 | 1 | 0 | 0 |
| `7a` | TP | 11 | 2 | 7 | 0 | 2 | 1 |
| `7a` | PP | 15 | 4 | 9 | 0 | 2 | 1 |
| `7b` | TT | 3 | 0 | 3 | 0 | 0 | 0 |
| `7b` | TP | 30 | 2 | 24 | 2 | 2 | 2 |
| `7b` | PP | 46 | 7 | 25 | 1 | 13 | 12 |
| `7c` | TT | 3 | 0 | 3 | 0 | 0 | 0 |
| `7c` | TP | 16 | 0 | 4 | 2 | 10 | 0 |
| `7c` | PP | 24 | 1 | 0 | 0 | 23 | 5 |
| `7d` | TT | 3 | 0 | 3 | 0 | 0 | 0 |
| `7d` | TP | 13 | 1 | 0 | 0 | 12 | 0 |
| `7d` | PP | 24 | 4 | 0 | 0 | 20 | 0 |
| `7e` | TT | 2 | 0 | 0 | 2 | 0 | 0 |
| `7e` | TP | 20 | 2 | 0 | 0 | 18 | 0 |
| `7e` | PP | 43 | 7 | 0 | 0 | 36 | 0 |
| `7f` | TT | 2 | 0 | 0 | 2 | 0 | 0 |
| `7f` | TP | 8 | 0 | 0 | 0 | 8 | 0 |
| `7f` | PP | 21 | 0 | 0 | 0 | 21 | 0 |
| `7g` | TT | 2 | 1 | 1 | 0 | 0 | 0 |
| `7g` | TP | 13 | 3 | 0 | 0 | 10 | 0 |
| `7g` | PP | 21 | 6 | 0 | 0 | 15 | 0 |
| `7h` | TT | 1 | 0 | 0 | 1 | 0 | 0 |
| `7h` | TP | 6 | 0 | 0 | 0 | 6 | 0 |
| `7h` | PP | 22 | 1 | 4 | 0 | 17 | 0 |
| **all** | **TT** | 21 | 2 | 13 | 6 | 0 | 0 |
| **all** | **TP** | 117 | 10 | 35 | 4 | 68 | 3 |
| **all** | **PP** | 216 | 30 | 38 | 1 | 147 | 18 |

The patterns excluded above (both crossings on `S = 0`), run with the seed moving on `D = 0`:

| | shape | patterns | excluded | unit ideal by `modStd` | non-empty | undecided | of the undecided: empty mod p |
|---|---|---:|---:|---:|---:|---:|---:|
| **all** | **TT** | 2 | 0 | 1 | 0 | 1 | 0 |
| **all** | **TP** | 10 | 0 | 5 | 0 | 5 | 0 |
| **all** | **PP** | 30 | 0 | 16 | 1 | 13 | 0 |

The known board on `7b` (all degree-4 patterns passing O1 and O2; `other` = patterns not of the two-line
shape):

| | shape | patterns | excluded | unit ideal by `modStd` | non-empty | undecided | of the undecided: empty mod p |
|---|---|---:|---:|---:|---:|---:|---:|
| **all** | **TT** | 3 | 0 | 3 | 0 | 0 | 0 |
| **all** | **TP** | 30 | 0 | 30 | 0 | 0 | 0 |
| **all** | **PP** | 46 | 0 | 46 | 0 | 0 | 0 |
| **all** | **other** | 81 | 0 | 81 | 0 | 0 | 0 |


`modStd` verdicts as in part A: a non-empty verdict is certified, a unit ideal is not. "Empty mod p" is
the verdict of the same system modulo 32003 (plain standard basis, from a run that was interrupted after
101 systems): weaker evidence from one prime, shown for systems that the `modStd` run did not reach or
finish. The `modStd` runs were bounded batches (45 to 60 s per system); they
reached `7a`, `7b` and part of `7c` for the shapes `TP` and `PP`, so the other configurations are open there. Per-pattern records:
`seed_census_S0.json`, `seed_census_D0_complement.json`, `seed_census_bremner.json`.
*Status: computer algebra / numerics only (certified where "non-empty"; a unit ideal by `modStd` is not
certified over `Q`; the last column is evidence from one prime).*

### B.3 The curves found

Every image is analysed by `seeds_analyse.py`: rational parametrisation (Sage), the genus criterion and
the relation constants (`lowdeg.analyze` of `search/low-degree`, independent of this track), and for
trivial classes the tower of `search/low-degree` down to a quartic `y² = q(x)`, its Jacobian, conductor,
rank bounds (PARI `ellrank`) and analytic rank. For `Ω` and `Ω₂` this second computation agrees with
`solutions_d4.py` (conductors 48 and 24, rank 0). Data: `seed_curves.json`.

**`Ω₄` on `7h`** (released `(−1,−1)`, `(0,0)`), not through `P0`, invariant under `S ↔ D`:

    64(S⁴ + D⁴) + 272 m (S³ + D³) − 47 S²D² − 128 m SD (S + D) + 208 m²(S² + D²) − 272 m² SD − 144 m³(S + D) − 144 m⁴ = 0.

It passes twice through the triple point of the grid line `j = 1` and twice through that of the grid line
`i = 1` (common cell `(1,1)`). With the parametrisation of `seed_curves.json` (binary forms in `t, u`) and
`P = 263t² − 188tu − 28u²`, `Q = 1663t² − 2008tu − 368u²`:

| cell | value | cell | value |
|---|---|---|---|
| `(−1,0)` | `100 (80t² − 77tu − 4u²)²` | `(0,−1)` | `(631t² − 526tu − 176u²)²` |
| `(−1,1)` | `(41t − 28u)² P` | `(0,1)` | `9 (t − 8u)² P` |
| `(1,−1)` | `−25 (t − 2u)² Q` | `(1,0)` | `−36 (2t − u)² Q` |
| `(1,1)` | `−P Q` | | |

- `B = 4` (the roots of `P` and of `Q`, two conjugate pairs), `r = 2`; every relation constant is a square, so
  the 16 components of the lift are defined over `Q`: `z1² = P`, `z2² = −Q`, genus 1.
- Jacobian `y² + xy + y = x³ + x² − 10x − 10` (conductor 15, torsion of order 8), rank 0 (`ellrank` bounds
  `[0, 0]`, analytic rank 0). So each component has 0 or 8 rational points; the search on the quartic model
  `y² = −550998028800000000 (47x² + 28x − 82)(1127x² − 1052x + 188)` up to height 1000 finds none.
- Rational points of `Ω₄` on `S = 0`: `(1 : 0 : −3)`, `(4 : 0 : 3)`, `(1 : 0 : −1)`; on `D = 0`: their images under
  `S ↔ D`. None is a seed (the kept values there are not squares up to one factor).
- So `Ω₄` is a fourth curve with trivial classes and a genus-one lift, the first one off `P0`, with bad
  reduction at 5; it carries at most finitely many boards (rank 0) and none was found. Whether the lift
  has a rational point at all was not decided.

**Three quartics with non-trivial classes.** Their lifts have genus 1 and components defined only over a
quadratic field, so they carry no rational board with non-zero kept entries on their smooth locus
(Proposition C2 of `search/low-degree`):

- `Ψ₁` on `7e`, class 3: `S⁴ + 8S³m + 10S²m² − 2DS³ − 4DS²m − 2DSm² + D²S² − 4D²Sm + 4D²m² − 3m⁴ = 0`;
- `Ψ₂` on `7e`, class 2: `S⁴ + 6S³m + 5S²m² − 4Sm³ − 2DS³ − 6DS²m − 4DSm² + D²S² + 8D²m² − 4m⁴ = 0`
  (same pattern as `Ω₂`: the pattern system has two curves);
- `Ψ₃` on `7c`, class `−2`:
  `4D⁴ − 4D³S + 8D³m − 3D²S² − 4D²Sm + 16D²m² + 2DS³ − 6DS²m + 4DSm² + 24Dm³ + S⁴ + 2S³m − 3S²m² + 4Sm³ + 12m⁴ = 0`.

They were not compared with `surfaces/invariants/curve_catalogue.json`.

**Images that are not birational quartics.** A conic with two crossings on it, covered twice with the
two remaining odd places as branch points, solves the same equations: `m² + S² = D²` on `7a`,
`D² − SD + Sm + m² = 0` on `7b`, and pairs of conjugate conics over `Q(i)` (`7b`) and `Q(√3)` (`7f`, `7h`). These
are conics of the conic census of `search/low-degree`.

**The three curves through `P0`** reappear with all their intersection points with `S = 0`: `Ω` at `z = 0`
and `4z² = 3`; `Ω₂` at `z = 0` and `z = 3/5`; `Ω₃` at `z = 0` and the roots of `z³ − 2z² + 9z + 8`.

*Status: computer algebra / numerics only.*

### B.4 Seeds on `S = 0` and `D = 0`, and the known board

- For every curve found, the rational points on `S = 0` and on `D = 0` are listed in `seed_curves.json` with
  the values of the kept cells there. **The only seed among them is `P0`** (on `Ω`, `Ω₂`, `Ω₃`).
- **Theorem S1 (the known board).** Let `C` be a plane quartic over `Q` with a rational place over the known
  board `(180625 : −41496 : −138600)` of `7b`. Then no component of the lift of `C` to `X_{7b}` has genus at
  most one. *Proof.* Rational normalisation: `C` has one of the patterns of Proposition BC2
  (`search/branch-census`); its classes are trivial by Theorem 3′, so Lemma O1 applies, and Lemma O2 holds
  for every quartic; the 160 remaining pattern systems with these seven leading coefficients are the unit
  ideal over `Q` (`origin_seeds.py --seed bremner --all-shapes`; the stabiliser of `7b` is trivial, so the
  160 orbits are all patterns). Elliptic normalisation: only `Φ`, on `7g`. ∎
  *Status: computer algebra / numerics only, on top of O1, O2 (written proofs, unrefereed) and Theorem 3′
  (unrefereed).* This extends the statement of `search/catalogue-lifts` (lines and conics through the
  known board) to degree 4.

## What is proved and what is computed

| statement | status |
|---|---|
| Theorem S1 (no quartic of the prize shape through the known board) | computer algebra / numerics only (160 unit ideals by `modStd`, not certified over `Q`) on top of unrefereed lemmas |
| Theorem A1 (degree 5 through `P0`, three odd places) | computer algebra / numerics only (14 unit ideals by `modStd`, not certified over `Q`) |
| degree 5 through `P0`, four odd places | open for the systems of the last column of the table in §A |
| two-line quartics: the list of §B.3 is complete for the patterns counted "empty" or "non-empty" in §B.2 | computer algebra / numerics only (the "empty" verdicts are unit ideals by `modStd`, not certified over `Q`) |
| two-line patterns in the column "undecided" | open (evidence modulo 32003 where stated) |
| `Ω₄` on `7h`: trivial classes, Jacobian of conductor 15, rank 0 | computer algebra / numerics only (2-descent; analytic rank 0) |
| "a moving seed on a line finds every quartic with the pattern" | written proof, unrefereed (§B.1) |

`modStd` is Singular's modular standard-basis algorithm, run with its final verification (default
`exactness = 1`). By the [Singular manual](https://www.singular.uni-kl.de/Manual/latest/sing_1411.htm),
that verification shows that the result is a standard basis and contains the ideal; it is a standard basis
of the ideal itself only when the generators are homogeneous or the ordering is local, and otherwise only
with high probability. The systems of this part contain a Rabinowitsch equation and are not homogeneous.
So a non-unit result certifies that a system is not empty, while a unit ideal is evidence and not a
certificate over `Q`, unlike the direct standard bases of `REPORT.md`. (An earlier version of this page
called these unit ideals exact; that was wrong.) To certify one, compute a standard basis over `Q`
directly, or homogenise the generators and apply `modStd` to the homogeneous ideal: the system is empty
exactly when a power of the homogenising variable lies in it. A first round of these runs used `modStd` with its default
parallel workers and was interrupted; nothing from that round is counted here. Every number in this
part comes from the single-process rerun (`origin_census.run_singular` starts Singular with `--cpus=1`
in its own session and kills the process group when the run ends).

## Statements for Lean

Elementary (polynomial identities, `ring`): the seven cell identities of `Ω₄` in the table of §B.3 and the
vanishing of its equation on the parametrisation; for `Ψ₁`, `Ψ₂`, `Ψ₃` the identities "product of the cells of
a relation = class × square" behind the classes 3, 2, −2 (data in `seed_curves.json`, key `relations`).
Finite: the count 354 of two-line patterns and the 160 patterns of Theorem S1. Not elementary: rank 0 of
the curve of conductor 15; the unit ideals (verdicts of `modStd`, not certified over `Q`).

## State for resumption

This section replaces the one in `REPORT.md`.

**Complete.** Everything listed as complete in `REPORT.md` (degrees 2 to 4 through `P0`); Theorem S1;
Theorem A1; the two-line census for the patterns settled in §B.2 with the analysis of every curve found.

**Half-done, with exact pointers.**

- **Two-line census, seed line `S = 0`:** 68 patterns with a triple and a pair and 147 with two pairs are
  undecided (not reached, or over the 45–60 s limit); they are listed with their masks in
  `seed_census_S0.json` (key `undecided`). Resume, in bounded batches:
  `python search/origin/origin_seeds.py --seed S0 --shape TP --out RAW --timeout 300 --retry` and the same
  with `--shape PP`. A system settled so far took 1 to 60 s.
- **Seed line `D = 0` for the 42 patterns with both crossings on `S = 0`:** 19 undecided
  (`seed_census_D0_complement.json`); resume with
  `python search/origin/origin_seeds.py --seed D0 --complement-of S0 --out RAW --timeout 300 --retry`.
- **Degree 5, four odd places:** 62 systems undecided (§A), command there.
- The raw per-system records are not in the repository; the settled systems of this part can be recomputed
  in about 25 minutes with the commands of "Reproduction".

**A pitfall to avoid when resuming.** `modStd` (modstd.lib) forks one worker per core for every call
unless Singular is started with `--cpus=1`; a time-out that kills only the top Singular process leaves
those workers running as orphans, and a batch of systems then overloads the machine within minutes. The
runner in `origin_census.py` now forces `--cpus=1`, starts Singular in its own session and kills the whole
process group on exit and on time-out. Check with `ps` that one Singular process exists per running job
before starting a batch, and keep the same rule on any other machine.

**Next, ranked.**

1. Finish the two-line census (the undecided systems above), then run the `S0` marking on **all** degree-4
   patterns, not only the two-line ones, and **without Lemma O1**: that is the complete unrestricted census
   of rational quartics with a lift of genus at most one on the seven-square surfaces, which
   `search/branch-census` could not finish with the direct method. With `modStd` a system takes seconds to a
   minute; there are 3,898 pattern orbits (3,546 after O2). Every curve found goes through
   `seeds_analyse.py`: trivial classes and positive rank is the prize.
2. Degree 5, four odd places: the 62 systems of §A. The `--rab` variant settles the three-place ones; for
   four places use the explicit structure (a complete kept row or column with a triple mask is three
   squares in arithmetic progression times one linear factor, `q± = u² ± 2uv − v²`, `q₀ = u² + v²`), which
   removes four unknowns per complete line.
3. Degree 6 through `P0`, the elliptic sextics with `B = 0`, the lifts of genus 2 to 5 and the direction
   sieve: unchanged from `REPORT.md` (items 3 to 5 there).
4. `Ω₄`: decide whether its lift has a rational point (local solubility of the quartic model in
   `seed_curves.json`); with rank 0 it cannot give infinitely many boards either way. Look for the analogue
   of Proposition O6 that explains it (two-line family for the column `j = 1` and the row `i = 1`, common
   cell `(1,1)`, invariant under `S ↔ D`).

## Reproduction

From the repository root; `SINGULAR` = Singular 4.4.1; `SAGE_PYTHON` = Sage's python (for
`seeds_analyse.py` only); `python` = the repository's environment. Times single-threaded.

| command | what | time |
|---|---|---|
| `python search/origin/origin_seeds.py --seed bremner --all-shapes --out RAW` | Theorem S1 (160 systems) | 15 s |
| `python search/origin/origin_seeds.py --seed S0 --shape TT --out RAW` | two triples (19 systems) | 1 min |
| `python search/origin/origin_seeds.py --seed S0 --shape TP --out RAW --timeout 60` | triple and pair | 39 of 107 settled in 10 min; the rest open |
| `python search/origin/origin_seeds.py --seed S0 --shape PP --out RAW --timeout 45` | two pairs | 39 of 186 settled in 10 min; the rest open |
| `python search/origin/origin_seeds.py --seed D0 --complement-of S0 --out RAW` | the 42 patterns with both crossings on `S = 0` | 23 of 42 settled in 10 min |
| `python search/origin/origin_seeds.py --seed S0 --char 32003 --out RAW` | the same systems modulo 32003 (evidence) | not completed (101 systems) |
| `python search/origin/seeds_summary.py S0 RAW` (also `D0 --complement-of=S0`, `bremner`) | the tables of §B.2 | 10 s |
| `python search/origin/seeds_analyse.py RAW` | §B.3; `seed_curves.json` | 2 min |
| `python search/origin/origin_roots.py --degree 5 --rab --b 3 --out RAW5 --timeout 150` | Theorem A1 | 10 min |
| `python search/origin/origin_roots.py --degree 5 --rab --b 4 --out RAW5 --timeout 600` | degree 5, four places | not completed |
| `python search/origin/summarize.py RAW5` | the table of §A | 10 s |

All runs are resumable (one JSON line per system; `--retry` reruns time-outs; `--deadline` stops a batch).
EOF
