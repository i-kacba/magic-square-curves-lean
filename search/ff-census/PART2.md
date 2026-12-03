# Finite-field census, part 2: split primes, the seventh cell, the primes 2 and 3

Track `ff-census`, second round, stopped at the wind-down of 2026-12-03. Continues `REPORT.md`
(refereed in `reviews/ff-census/REPORT.md`; the referee's corrections are applied there, see the end
of this file). Status labels as in the repository README.

## Outcome

1. **Anchors without a bitset (Lemma A).** A new anchor mode enumerates the first cell form by its
   factorisation pattern instead of a breadth-first search over all `p^d` forms, so large primes are
   no longer limited by memory. It is valid when the first conic step splits over `F_p`, which holds for
   every configuration when `p = 1 mod 8`. It gives exactly the same classes as the bitset mode for all
   twelve seven-, eight- and nine-square configurations at `p = 17` (`d <= 6`), `p = 41` (`d <= 5`) and
   `p = 73` (`d <= 4`). The split hypothesis is necessary: at `p = 11` (non-split) the mode misses a
   class on `7h` in degree 6. Status: Lemma A written proof, unrefereed; agreement computer algebra.
2. **Root degree 6 at `p = 73` (stopped by the wind-down).** `7a`: complete, **no class** (all 4
   batches). `7b`: batches 0 and 1 of 4, no class. The other ten configurations and `7b` batches 2–3
   were not run. Consequences, with the hypotheses of `REPORT.md` (computer algebra plus refereed
   Theorems R, R'):
   - a non-degenerate curve of geometric genus 0 and degree at most 6 on `X_7a` has bad reduction at
     every prime of residue degree one above 73 (degree at most 5 was already in Theorem G);
   - on `X_7a` no curve of root degree at most 6 has a good chart at 73;
   - Theorem N, under its hypotheses, extends to degree 6 on `7a` only.
3. **Root degree 7, and `p = 97`: not run.** The enumeration visits about `p^(d-1)` combinations of the
   five cells fixed by the two conic steps. Remote timings: `d = 6` at `p = 73` takes about 20 minutes
   per configuration, at `p = 97` about 80 minutes; `d = 7` at `p = 73` takes about 49 hours per
   configuration. Degree 7 needs a different idea ("State for resumption", item 2).
4. **The primes 2 and 3 (item 3): no useful census.** Argument in section 3. Status: written argument,
   unrefereed.
5. **Seventh cell over six-square curves (item 2): started, stopped at the wind-down.** At `p = 5`, the
   six-square census to root degree 8 (15 configurations; `6p` needs a free step and was left out)
   gives 58 (class, released cell) pairs whose seventh cell has at most four zeros of odd order mod 5.
   The three rigid lifting ones of degree 4–8 have 8, 12 and 14 odd zeros in characteristic 0
   (zeros merge mod 5), so their seven-cell lifts have genus 3, 5 and 6. The pairs with no odd zeros
   reproduce seven-square census classes (for example the `Q(i)`-curve on `7d` in degree 8 from `6l` and
   `6g`). The non-rigid six-square classes (most of them) are undecided. No candidate of genus at most
   one, and nothing to report under rule 7.

No new magic square with seven square entries was found.

## 1. Lemma A: anchors from factorisation patterns

Setting of `REPORT.md` section 3: the anchor `x_w` is the first known cell; the first conic step solves
`X^2 - r^2 Y^2 = c x_w^2` (the triple through `w`), with `r^2 = 1/2` or `-1` depending on whether `w` is an
endpoint or the midpoint.

**Lemma A.** Let `p > d`, `d <= 7`, and suppose `r` lies in `F_p` (true for both relation types when
`p = 1 mod 8`). If the census at `(A, d, p)` has a non-degenerate tuple with anchor `x_w`, then `x_w` is
`PGL_2(F_p)`-equivalent, up to scalars, to a form in one of three families:
- **R1:** `t * h` with `h(x, 1) = f` monic of degree `e <= d - 1`, `f_(e-1) = 0`, and the first non-zero
  coefficient among `f_(e-2), f_(e-3), ...` (if any) in a fixed set of coset representatives of `F_p^*`
  modulo `j`-th powers (`j` its distance from the top);
- **C3:** `Q3 * h` with `Q3` a fixed irreducible cubic and `h` monic without rational roots;
- **QQ:** `Q0 * Qj * h` with `Q0 = s^2 - NR t^2`, `Qj` one of the representatives of the orbits of the
  other irreducible quadratics under the stabiliser of `Q0`, and `h` monic without rational roots.

*Proof.* The solutions are `X - rY = U`, `X + rY = V` with `U V = c x_w^2` and `U` of degree `d`,
`U = lambda prod rho_i^(b_i)` over the irreducible factors `rho_i` (multiplicity `a_i`) of `x_w`. If `b = a`
(the balanced divisor), `U` and `V` are multiples of `x_w`, so `X`, `Y` are proportional to `x_w` and the
tuple is degenerate. A non-balanced `b` with `sum b_i deg rho_i = d` exists iff there is a non-zero
`e_i = b_i - a_i` with `|e_i| <= a_i` and `sum e_i deg rho_i = 0`. For `d <= 7` this forces a rational
root, a cubic factor, or two distinct quadratic factors. Without the first two, at most one quadratic
`rho` (multiplicity `a <= 3`) and at most one factor of degree at least 4 occur: `e_big = +-1` needs
`2|e_rho| = deg_big >= 4`, so `a >= 2` and `d >= 8`; `e_big = 0` forces `e_rho = 0`. Then:
- `PGL_2(F_p)` is transitive on rational points;
- the affine stabiliser of infinity normalises `h` by a translation (killing `f_(e-1)`, since `p > e`) and a scaling (fixing the coset of the first lower coefficient);
- `PGL_2(F_p)` is transitive on cubic points (stabiliser of order 3) and on quadratic points;
- the second quadratic point is moved by the stabiliser of the first.

QED. *Status: written proof, unrefereed.*

When `r` is not in `F_p` the divisors are taken over `F_(p^2)`, where an irreducible factor of even
degree splits and gives non-balanced divisors by itself. The mode then refuses to run (exit code 2).
This is not a formality: at `p = 11`, `7h`, `d = 6` the bitset mode finds two classes and the pattern
mode only one.

**Two further speed-ups, both exact.**
- Conic solutions proportional to a cell of the right side `G` (the balanced divisor), or with `X ~ Y`
  or a zero coordinate, are dropped before the inner loop; they give degenerate tuples only.
- On the last conic step each checked cell's value is tested to be a square or zero at 12 rational
  points before any form is built. A tuple failing the test has a checked cell that is not a square,
  so it is not a census tuple.

**Validation** (`compare_modes.py`, outputs in `data/part2/cmp17.txt`, `cmp41.txt`, `cmp73.txt`): bitset
and pattern modes give identical class sets for all twelve configurations at `p = 17`, `d <= 6`;
`p = 41`, `d <= 5`; `p = 73`, `d <= 4`. This includes the positive cases: `7d`, `7e`, `7f` at 17
(degree 4) and `7f`, `7h` (degree 2), `7g` (degree 4) at 73. Status: computer algebra only.

## 2. Root degree 6 at `p = 73`: exact account

Command per job (on the remote machine; one batch is about 5–6 minutes there):
`census 73 6 CELLS --anchors pattern --skip-planar --quiet --batch K/4`, with `CELLS` the cell string of
`run_census.py`. Output: `data/part2/p73_d6_batches.txt` (the `SUMMARY` lines; a `CLASS` line would
appear above its `SUMMARY`).

| configuration | batches run (of 4) | classes |
|---|---|---|
| `7a` | 0, 1, 2, 3 (complete) | 0 |
| `7b` | 0, 1 | 0 |
| `7c`–`9a` | none | not run |

The pattern anchors at `d = 6`, `p = 73` number 1,029,608 (R1 805,352; C3 129,648; QQ 94,608). Batch `K`
takes the anchors with index `= K mod 4`.

## 3. The primes 2 and 3 (item 3)

Theorem L of `seven/marks/PART2.md` puts every non-degenerate board in the disc `S, D in 8 Z_2`, `m = 1`
(and `S, D in 3 Z_3`). **There is no census at 2 or 3 in that disc that can exclude anything.**

On the disc every cell is `1 + 8u` with `u = iS' + jD'` in `Z_2` (`S = 8S'`, `D = 8D'`). Units congruent
to 1 mod 8 are squares in `Z_2`, with square root `1 + 4y` given by a convergent binomial series. So
`X_A -> P^2` is a trivial `(Z/2)^(k-1)`-cover over the disc. In the rescaled coordinates `x_c = 1 + 4y_c`
the equations become `y_c + 2y_c^2 = i S' + j D'`. This model is smooth over `Z_2`, and its special fibre
is the affine plane: the `y_c` are linear in `(S', D')` mod 2. The same holds at 3 with `x_c = 1 + 3y_c`,
`2y_c + 3y_c^2 = iS' + jD'`.

For parametrisations through the disc, the relations among the `y_c` reduce mod 2 to the linear relations
among the cells. Their Jacobian has full rank, so every tuple over `F_2` lifts (Hensel). The 2-adic space
of such parametrisations has the dimension of the space of all plane maps (`3(d + 1)`), not the negative
expected dimension of the census.

Hence a "census at 2 through the disc" contains every linear tuple and excludes nothing: near
`(1 : 0 : 0)` the seven-square condition is invisible 2-adically and 3-adically. What 2 and 3 give is
Theorem L's test on a given curve (does its plane image have a smooth `Q_2`-point in the disc), not a
finite list of residue classes. A usable combination is the other way round: take the lifting classes
of a census at a good split prime and test their exact models with Theorem L. All lifting classes
found so far are defined over `Q(sqrt 3)`, `Q(sqrt 2, sqrt 3)` or `Q(i)`, and none is over `Q`, so none
reaches that test. *Status: written argument, unrefereed.*

## 4. Seventh cell over six-square curves (item 2, partial)

`seventh.py` takes a six-square run file and, for every birational class (exact map degree) and each of
the three released cells, counts the zeros of odd order of that cell's form over the algebraic closure,
`n` (degree-weighted, infinity included). The preimage on the seven-cell surface is the double cover
branched there, of genus `n/2 - 1`. In a good chart zeros can only merge mod `p`, so
`n(F_p) <= n(char 0)` with equal parity. Hence `n(F_p) <= 4` is a necessary filter for genus at most one.
Lifting candidates are then recounted on the `p`-adic lift (PARI `factorpadic`).

Run at `p = 5`, `e <= 8`, configurations `6a`–`6o` (`6p` needs a free step). Odd root degrees give no
classes. Histogram of `n` by root degree (`n`: number of pairs):

| `e` | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|---|---|---|
| 2 | | 3 | 6 | | | | | | |
| 4 | 8 | | 13 | 6 | 69 | | | | |
| 5 | | | | 5 | | 7 | | | |
| 6 | 10 | | 8 | 4 | 104 | 34 | 266 | | |
| 8 | 7 | | 3 | 3 | 44 | 21 | 226 | 148 | 865 |

The 58 pairs with `n <= 4` and their lifting tests are in `data/part2/seventh_p5_candidates.jsonl`:
- **Degree 2:** the `Q(sqrt 6)` conics (`6j`, `6n`, `6o`), whose lifts are in Theorem K of
  `search/low-degree`.
- **Degrees 4–8, rigid and lifting with `n = 2` or `4` mod 5:** `6f` (`e = 4`, cell `(0,1)`), `6n`
  (`e = 6`, `(0,1)`) and `6k` (`e = 8`, centre). In characteristic 0, `n` is 8, 12 and 14: genus 3, 5
  and 6.
- **`n = 0`:** the curve splits on the seven-cell surface. These reappear in the seven-square census
  of the same degree (`6l`, `6g` in degree 8 over `7d`, consistent with the `Q(i)` curve).
- **Non-rigid classes:** tangent space larger than the gauge orbit, as on K3 surfaces in
  characteristic `p`. These are the majority and are undecided.

Not done: degrees 9–10 at `p = 5` (started, stopped at the wind-down), other primes, the non-rigid
classes, and the field tests. The intersection-polynomial field test in `seventh.char0` gave unstable
answers and is not used for any claim.

## State for resumption

**Complete.**
- Lemma A and the pattern anchor mode (`census.cpp --anchors pattern`), validated against the bitset mode.
- `census.cpp --batch K/N` (resumable batches).
- The degree-6 census at 73 for `7a`.
- The answer for item 3.
- The referee's corrections to `REPORT.md`.

**Half-done, with exact pointers.**
1. `d = 6`, `p = 73`: missing `7b` batches 2, 3 of 4 and all 4 batches of `7c`, `7d`, `7e`, `7f`, `7g`,
   `7h`, `8a`, `8b`, `8c`, `9a` (42 jobs of about 6 minutes on the remote machine, two at a time: about
   2 hours). Each job is `census 73 6 CELLS --anchors pattern --skip-planar --quiet --batch K/4`. A
   driver that skips finished batches exists in the private run folder (`split/driver.sh 73 6 4 PARITY`);
   its results are in `split/results/`.
2. Seventh cell: six-square census at `p = 5` for `e = 9, 10` (about 10 minutes), then `seventh.py --lift`.
   The non-rigid six-square classes need a lifting test with tangent excess above one (the second-order
   test of `REPORT.md` handles excess one only).

**What to do next, and why.**
1. Finish `d = 6` at 73 (two hours, no new code): with Theorem N it covers every negative rational curve
   of degree 6 with good reduction above 73.
2. For degree 7 and for 97, replace the `p^2` loop over the two unit parameters by algebra. For
   configurations whose third check is again a pair through the anchor (for example `7f`), the check
   is a linear relation `t3 = t1 - t2` among Laurent forms `mu M^2 + c^2 x_w^4 / (mu M^2)`. Each triple
   of divisor classes then gives a small linear system in `(mu_i, 1/mu_i)`, so the cost per anchor is
   `N^3` small solves instead of `(pN)^2` combinations, independent of `p`. Singleton check cells still
   need the pointwise loop.
3. The seventh-cell route at higher degree only after a lifting test for non-rigid classes. Otherwise
   most candidates stay undecided.

**How to rerun** (from the repository root; `BIN` any build directory):
```sh
g++ -O2 -std=c++17 -o BIN/census search/ff-census/census.cpp
cd search/ff-census
python3 compare_modes.py --bin BIN/census --p 17 --d 1 2 3 4 5 6 --cache BIN   # section 1 validation
BIN/census 73 6 101111101 --anchors pattern --skip-planar --quiet --batch 0/4   # one batch of section 2
python3 run_census.py --bin BIN/census --out six.jsonl --k 6 --names 6a 6b 6c 6d 6e 6f 6g 6h 6i 6j 6k 6l 6m 6n 6o \
    --p 5 --d 1 2 3 4 5 6 7 8 --cache BIN --skip-planar                         # section 4 input
../../.venv/bin/python seventh.py six.jsonl --lift --out cand.jsonl            # section 4
```

## Referee corrections applied to `REPORT.md` (this round)

1. Visibility statements narrowed to cases with a good chart or good reduction and a verified degree
   range: outcome item 4, sections 4(d), 4.1, 4.2, 5. The table row on reducible or non-reduced special
   fibres now says there is no general passage to a census class.
2. Proof of Theorem R': "generic degree one" of the normalisation instead of "isomorphism on generic
   fibres".
3. Proof of Theorem G: map degrees from the exact gcd of the generic fibre (now also in `analyze.py`);
   existence of the lifts from the exact models, not from finite-precision Newton lifting.
4. Theorem G stated plainly as a bad-reduction statement for curves over `Q`; Theorem N keeps good
   reduction at 73 and degree at most 5 as hypotheses.
5. Second-order test: the case `v(p)/2 < v(u) < v(p)` is now included.
6. Status labels of R, R', Lemma P, the second-order test and Theorems G, N, E updated to "independently
   refereed".
