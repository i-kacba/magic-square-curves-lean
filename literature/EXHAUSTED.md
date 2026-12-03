# What others have already tried (do not repeat)

Each item: what was done, by whom, how it was established, the exact claim, and why repeating it is
low-value. Status labels as in `REPORT.md`. "MN" = MagicNumbers archive
(https://labs.ofertiber.com/magic-square/research.html, archive snapshot generatedAt 2026-10-04;
AI-written, AI-reviewed, never human-refereed). Record names are the archive's document paths.

## 1. Exhaustive searches (bounded; `computer algebra / numerics only`)

| What | Bound | Who / when | How established | Source |
|---|---|---|---|---|
| Nine distinct positive squares | centre root c ≤ 10^15 (centre entry ≤ 10^30) | MN, validated 2026-10-04 | GPU (Metal) search over prime factorisations of the centre (primes ≡ 1 mod 4 only, ≥ 3 distinct primes, plus proved filter theorems); journal re-checked by validators sharing no production code (384,051,259 records above 10^14); independent census of centres and pairs; Z3-backed join proof; source review of the 10^14→10^15 step by an AI only; "No second full candidate search was run" | MN `research/completed-validation-20261004/README.md` |
| Same, earlier bound | centre root ≤ 10^14 | MN (validation 2026-09-13); Chaffin (~2008, for ≥7 squares, see below) | as above | MN `research/validation-closure-20260913/REPORT.md` |
| ≥ 7 squares, square centre cell | centre cell ≤ 10^28 (centre root ≤ 10^14) | B. Chaffin, ~2008, page dated 2019-11-17 | Boyer configurations 7.I–7.VI; pairs of two-square decompositions of 2E; no code or certificate published | https://benchaffin.com/magic-squares/magic-squares.html |
| ≥ 7 squares, non-square centre cell | centre cell ≤ 10^14 | Chaffin, same | configurations 7.VII–7.VIII | same |
| ≥ 7 squares, square centre | centre root ≤ 10^8 (entries ~10^16); non-square entries may be negative | MN, 2026-09-28 | two independent programs (factorisation scanner vs. exact-fraction brute force up to 5000; six-square cross-check found and fixed a chart bug); only Bremner's board (235,294 hits, all multiples of it) | MN `research/near-miss-curves-20260928/README.md` |
| ≥ 7 squares, non-square centre (≥ 3 full opposite pairs) | centre ≤ 5·10^10 | MN, same | sum-triple search in the set of offsets; validated against brute force to 5·10^5 | same |
| Magic hourglass (a seven-square configuration) | centre element < 25·10^24 | D. Buell, preprint (1999, posted 2004) | search; lineage review says "limited to lines whose entries are coprime" | Bremner II §1; http://www.multimagie.com/Buell.pdf |
| Six-square boards, test 7th/8th/9th entry | > 116,000,000 six-square squares | R. Rathbun, March 2010 | search, no certificate | multimagie Latest-research page |
| Points on the rank-4 curve y^2 = x^3 − x^2 + 7528505392x + 671534074163712 carrying the known example | "thousands of points" | R. Rathbun, March 2017 | group-law search | multimagie Latest-research page |
| Category VII parametrisation (12)/(13) | p + q + num(λ) + den(λ) ≤ 1000 | Bremner II §2 | search; only the known square | Bremner II |
| Other bounded searches (centre p²qr, every root ≤ 10^6, etc.) | various | uwe-schwarz archive (AI-generated), mystimath, Thompson, Morgenstern (entries ≥ 10^14 by 2006; step searches to 6·10^23) | as reported | MN `research/search-bounds-survey-20260930/README.md` (secondary; primaries not read by us) |

**Do not repeat:** any further exhaustive search below these bounds; point searches on six-square boards
testing a seventh entry.

## 2. Six-square families + search for a seventh square (`computer algebra / numerics only` unless noted)

- **Bremner II (2001):** infinite one-parameter families for all 16 six-square configurations (degrees 8–20);
  the seventh entry square is a hyperelliptic condition "in general of high genus"; searches found only the
  known example. `written proof, independently refereed` for the families.
- **MN near-miss phase (2026-09-28):** the 233 six-square boards with three full pairs (centres ≤ 10^9) lie
  largely on 19 lines through triple points of the arrangement; each such line is a fibre of the
  congruent-number fibration (fibre = 2-covering of y^2 = x^3 − v0^2 x, rank 2 or 3 by PARI `ellrank`);
  the seventh square is a genus-5 double cover of each fibre (finitely many points by Faltings);
  "special fibres" where the genus could drop are excluded because a ratio 2 is not a square (after a
  correction: also κ/ρ ∈ {±2, ±3}, splitting over Q(√2)). 380,000 group-law points (entries up to ~47,000
  digits): only the degenerate boundary point. The 57 genus-5 curves C_ij: Jacobian isogenous to E_A and four
  quotients E1..E4, Jacobian rank ≥ 6 (lower bounds 6–14), so Chabauty-Coleman inapplicable; elliptic
  Chabauty over biquadratic fields needs rank ≤ 3 but provable bounds were 7, 6, 10 (Magma online, GRH) for
  curve 6. A sporadic line 2415h + 5831u + 2363v = 0 gives a genus-17 curve. Conics through mask-A/B data: only
  forced ones.
  **Do not repeat:** group-law point searches on these fibres; Chabauty-Coleman on the 57 genus-5 curves
  without a new idea (covering collections / higher descent).
- **MN seven-square model through Bremner's example (2026-09-08):** for the positional pattern of the
  example, no affine formula through it; any rational formula through it must have even root degree ≥ 4
  (degree 2 reduces to two paths s±(t), both genus 5); fixed-parameter slices are genus 5; exact search over
  1,347,921 parameter pairs (denominators ≤ 96) gave only the known board. `written proof, unrefereed`.
- **MN gap family / tangent family (2026-09-08..12):** two specified infinite six-square families can never be
  completed (one via the rank-0 curve y^2 = x(x^2 − 7x + 64); an "osculating" family via a rank-1 quotient and a
  Mordell-Weil sieve mod 389). Same sieve "does not transfer directly to three sibling families".
  `written proof, unrefereed`.
- **MN genus-2 shortcut (2026-09-11):** two quintic Jacobians have ranks 5 and 4 → Chabauty blocked.
- **MN coupled six-square family (2026-09-11):** five square conditions define a genus-105 cover, locally
  soluble at all p ≤ 97.

## 3. Curve classification on the nine-square surface

| Claim | Who | Status |
|---|---|---|
| Finitely many curves of geometric genus 0 or 1 (algebraic quasi-hyperbolicity) | Bruin-Thomas-Várilly-Alvarado 2022, Thm 1.5 | `written proof, independently refereed` |
| No lines | Auel-Singer 2026, Prop. A.1 (Gröbner bases over Schubert cells, Magma) | `written proof, unrefereed` (computer-assisted) |
| Exactly 128 conics, all in the three-distinct-entry locus | MN `conic-classification-20260912` (elementary, binary forms) | `written proof, unrefereed` |
| Centre multiplicity ord_x(M) ≤ ⌊d/2⌋ on any rational curve of degree d | MN `center-divisor-assessment-20260912` | `written proof, unrefereed` |
| Genus-0 curves: exactly 256 exceptional curves + 128 conics | Carlson, aiXiv:2612.00004v1 (explicit ω_4, 4-web first integral) | `written proof, unrefereed`, AI-derived; under verification by another track |
| No second regular symmetric differential for m ≤ 9 other than ω_4, ω_4^2 | Carlson Remark 9.2 (mod 10^9+7, one program) | `computer algebra / numerics only` |
| 16 genus-1 curves over M = 0 | Auel-Singer Prop. 3.3 | `written proof, unrefereed` (Magma) |
| Complete low-genus classification: "NO-GO" without explicit twisted differentials | MN `low-genus-feasibility-20260912` | assessment |
| Genus-1 curves: degree ≤ 152 of the plane image, given Miyaoka 2008 "Remark G"; none over a plane quintic; the 16 centre curves have exactly 8 Q(i)-points each (all nodes) | Carlson's repository `experiments/genus1_bound/` (2 Dec 2026) | AI-written, "read by no person"; Magma-dependent |
| Lines through triple points ("slopes" k = r/s, s ≤ 500): 76,000 slopes closed by rank-0 Jacobian factors of genus-49 fibres; counterexample slopes 204/247, 333/442 where all factors have rank ≥ 1 | Kepler71 repository (Sep 2026) | AI-written, unrefereed |
| Seven-square, eight-square surfaces | — | **nothing found** (see REPORT "Gaps") |

**Do not repeat:** the line/conic classification; scanning curves degree by degree without a degree bound
(MN explains why that cannot be complete).

## 4. Local, Brauer-Manin and descent obstructions (MN, `written proof, unrefereed`)

- Congruence/local tests alone cannot prove impossibility: for any finite set of primes there are rational
  magic squares whose entries are squares p-adically at each (MN MATHEMATICAL_RESEARCH; crossed-5:6 local
  theorem).
- "For every finite subset B of Br(U), U(A_Q)^B ≠ ∅", with positive real roots (MN
  `finite-brauer-boundary-20260912`, via Harari's formal lemma). Coupled and root-dependent infinite families
  of Brauer classes also fail to obstruct.
- Explicit descent cover (square roots of 88 functions): infinitely many twists with adelic points (MN
  `explicit-descent-cover-20260914`, corrected after audit).
- Fermat's right-triangle theorem gives necessary conditions (two opposite roots never in the same square
  class) and kills one displayed twist family (x^4 + y^4 = 2) (MN `uniform-fourth-power-obstruction`).
- Open: the full and étale Brauer-Manin sets (Auel-Singer propose the étale route; MN: "a proposal, not a
  proof").

**Do not repeat:** finite Brauer-class or congruence-only exclusion strategies for the nine-square problem.

## 5. Arithmetic restrictions on primitive solutions (MN + classical)

Classical (Rabern 2003; reconstructed by MN): centre root odd, all its primes ≡ 1 (mod 4); block inequality
P^2 < 3(c/P)^2; at least three distinct centre primes (two-prime centres impossible; first claimed by the
AI-generated uwe-schwarz archive, reconstructed by MN). Squarefree three-prime centres impossible (repaired
proof). Four infinite three-prime classes excluded; relations between opposite-pair points such as
U·V = ±W^3 excluded; Robertson triples on y^2 = x^3 − n^2 x never collinear and never a group progression.
These constrain nine-square solutions only; they say nothing about seven squares.

## 6. Claimed proofs found defective

- O. Hill, arXiv:2510.08286v3, claims nonexistence; MN audit: "Its decisive step treats an equation that holds
  for one candidate as a polynomial identity and compares coefficients" (MN HILL_PROOF_AUDIT). Primary not
  yet re-read by us (see REPORT Gaps).
- Matt Parker's "Parker square" (Numberphile 2016) is not a solution (Boyer: "Invalid solution...").
