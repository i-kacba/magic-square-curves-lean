# Reading of an outside classification of the curves of genus ≤ 1 on the nine-square surface

5 December 2026. An independent reviewer of this project read the classification published by an
outside project and reports here what it states, what it rests on, and how it relates to this
repository. **Nothing of theirs was rerun here.** The judgement below is a reading, not a
verification; an independent replay with this project's code is planned.

Source: [drew2apps/magic-square-of-squares-lean](https://github.com/drew2apps/magic-square-of-squares-lean),
tag `v0.8.5`, commit `3aa8602` (4 December 2026). Everything there is written and reviewed by AI
models and read by no person, which that project states plainly. Its tiers: A Lean, B census by
computation, C written proof with a separate AI review, D computed, or an AI proof resting on quoted
theorems.

## Statement

Their Theorem G1E (`experiments/genus1_classification/G1E.md` §0; tier C). Over an algebraically
closed field of characteristic 0, every irreducible curve of geometric genus ≤ 1 on the minimal
resolution of the nine-square surface maps to a point or to one of 13 special lines: the nine cell
lines, S = 0, D = 0, S = D and S = −D. Hence the curves of genus 1 are exactly the 16 over the centre
line m = 0 (those of Auel–Singer), and the rational curves are exactly the 256 exceptional curves and
the 128 conics, which is a second proof of Carlson's theorem. No degree bound is used.

## Method

1. Nine explicit integer symmetric 24-differentials are regular on the resolution. The criterion is
   a set of order conditions at 18 divisor classes (the nine cell lines, the line at infinity, the
   eight exceptional divisors); it was checked by four programs, each with a perturbation control
   that fails as predicted.
2. A one-page argument of Bogomolov type: on a curve of genus 1 the nine forms restrict to constant
   multiples of one 24th power, and differentiating along the tangent lift gives rank ≤ 2 for a
   3 × 9 matrix built from the forms. So the tangent lift of every curve of genus ≤ 1 lies in a rank
   locus Z in the projectivised tangent bundle. The reviewer re-derived this step; it is correct.
3. Restrict to the generic line of a pencil (the slope c an indeterminate) and eliminate the
   direction: three integer combinations of 3 × 3 minors and two resultants in Q(c)[x] of formal
   degree 33,086. Every point of Z over that line gives a common root.
4. A squeeze. Lower bounds for the order of the resultants at each of the 13 special points of the
   line come from exact Newton polygons; the generic local supports come from exact computations at
   544 integer specialisations of c together with a degree bound in c. An upper bound for the degree
   of the gcd over Q(c) comes from one specialisation of c reduced modulo a prime. Both sides are
   27,184, so the gcd is the product of the special factors: Z has nothing over the generic line
   away from the special points.
5. A curve that is not a special line meets the generic line in a non-special point, so its tangent
   lift would give a non-special common root: contradiction. A rank count over F₂ and
   Riemann–Hurwitz give the genera over the 13 special lines: 17, 5, 1 (centre: 16 curves), 0
   (S = 0, D = 0: 64 conics each), 5. This agrees with the verification of Carlson's Table 1 in
   [`carlson/`](../../carlson/REPORT.md).

## What it depends on

The regularity of the nine forms; the exact supports at 544 slopes (about 75 CPU-minutes); one
modular gcd; the degree bookkeeping in c; standard algebra (resultants over a discrete valuation
ring, the Newton-polygon bound for multiplicities, Gauss's lemma). Not used: Miyaoka's inequality,
the degree bound 152 of [`reviews/genus-one-degree-bound/`](../genus-one-degree-bound/REPORT.md).
A separate route there certifies 1,977 lines of the pencil one by one and does need the bound 152.

Reviews inside that project, both by AI agents: one "holds with gaps" (two gaps, since fixed), which
reproduced the main route end to end with its own code and its own random matrices and obtained
27,184 on both sides; one "holds", with its own fourth implementation of step 1, its own code for
the lower bounds on all 544 slopes (no differences), and the upper bound by a different resultant
algorithm.

## Judgement of the reviewer

The reviewer read the proof and the two reviews. The logic is sound: the rank condition is a correct
necessary condition for genus ≤ 1; the squeeze is valid (the lower bounds are statements in
characteristic 0 from exact supports, the upper bound uses only specialisation, nothing modular is
lifted); the passage from the generic line to curves is correct; the controls (a planted conic, a
dropped special point, a perturbed form, forced special lines) fail in the predicted way, so the
certificate is not vacuous. The weak points are computational and each was implemented independently
at least once there: the regularity of the nine forms and the exact local supports.

**Verdict: credible, likely correct, at the same level as this project's own "refereed" items
(a written proof with an independent AI replication), pending a human reader.** Every constraint
proved in this repository for curves of genus 1 on the nine-square surface (plane degree ≤ 152;
meeting the exceptional locus; the half-space theorem; at most four odd multiplicities) holds for
the 16 centre curves, and the searches here found no other curve of genus 1.

## Consequences for this repository

- If the theorem holds, the open item "the list of curves of genus 1 on the nine-square surface"
  (first undecided plane degree 6) is settled.
- The 16 curves of genus 1 lie over m = 0 (centre entry zero), the exceptional curves over triple
  points (three zero entries), and the 128 conics carry at most three distinct entries. So no curve
  of geometric genus ≤ 1 meets the locus of nine distinct non-zero entries, and the conditional
  finiteness statement of [`literature/REPORT.md`](../../literature/REPORT.md) §C.2 needs only weak
  Bombieri–Lang for the resolved surface. With Faltings it also follows, unconditionally, that no
  curve on the surface carries infinitely many magic squares of nine distinct rational squares, over
  any number field. Neither statement gives non-existence or a height bound.
- The certificate method does not carry over directly to seven or eight squares: it needs at least
  three regular symmetric differentials, and none of degree ≤ 8 exists there
  ([`surfaces/differentials/`](../../surfaces/differentials/REPORT.md)). The node-branched double
  cover of `8a` is the one candidate.
- No contradiction with any result of this repository was found. That project still quotes the
  bound 518 ≤ ρ ≤ 544 for the Picard number of the nine-square surface; the value proved here is 426
  ([`papers/picard-numbers/`](../../papers/picard-numbers/main.pdf)).
