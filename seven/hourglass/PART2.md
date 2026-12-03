# The hourglass surface `7f`, part 2: curves with both bidegrees at least 2 (wound down)

Track `hourglass`, 2026-12-03, continuation of [`REPORT.md`](REPORT.md) (refereed:
[`reviews/hourglass-curves/REPORT.md`](../../reviews/hourglass-curves/REPORT.md), cited as *the referee*).
Wound down on the owner's instruction before the round was complete: the twist sieve and the `7a` write-up were
dropped, item 1 stops where the running enumerations had got. Notation, labels and **[geom]**/**[arith]** as in
`REPORT.md`. Scripts in `scripts/`, outputs in `data/`, all run from the repository root.

## Outcome

1. **[geom] The 24 further genus-one components (referee A2) are explicit.** Over the six genus-one conics
   `C_A^+-`, `C_B^+-`, `C_C^+-` the preimage in `P^1 x P^1` of each quartic `Q_X` is two graphs of bidegree
   `(1,1)` and two **rational curves of bidegree `(3,3)`**. Each `(3,3)` curve has a node at each of the four
   matching crossings and the profile: over every branch value of `u1`, three simple branches, two through the
   matching crossing (inertia cancels, `m = 0`) and one through a non-matching crossing (`m` of order 2). So
   `w = 2`, `G_D ~ (Z/2)^2` and the lift is **4 components of genus 1**; 6 x 4 = 24. The graphs also have
   `w = 2`, `|G_D| = 4`, 4 components each (24 more). Each `(3,3)` curve has the same four non-cancelling
   crossings as one of the graphs, plus the eight cancelling branches. `computer algebra` (exact factorisation
   over `Q(zeta12)`, branches by Newton polygons in `QQbar`; `conic_components.sage`).
2. **[geom] Both bidegrees `>= 2`: partial.** New exact tools: an additive `delta`-bound and a linear sieve
   on the coefficients of `F(u1, u2)` (§2). Results for `7f`:
   - **No curve with elliptic normalisation** has lifts of genus `<= 1` in bidegrees `(2,2)`, `(2,3)`, `(3,2)`,
     `(2,4)`, `(3,3)`: no profile survives the `delta`-bound. `computer algebra` (exhaustive).
   - Rational normalisation: `(2,2)`: 193 profiles, 93 pass the sieve, **72 decided (no curve), 21 open**;
     `(2,3)` and `(3,2)`: 612 each, 336 pass, **240 decided (no curve), 96 open** each; `(2,4)`: 160, 160, none
     decided; `(3,3)`: 10,289, 6,530, none decided (the six known `(3,3)` curves are among the survivors, a
     check of the sieve); `(4,2)`, `(3,4)`, `(4,3)`, `(4,4)`: not enumerated.
   No curve of genus `<= 1` with both bidegrees `>= 2` other than the 24 components of item 1 was found.
   `computer algebra, unrefereed`.
3. **[geom/arith] Theorem L in `P^1 x P^1`.** The all-equal board `(1:0:0)` has exactly three preimages
   `(u1, u2) = (-2 lam, -lam/2)`, `lam^3 = 1`, with `V^2 = -81 lam/16`; the four matching crossings are base
   points of the plane map (`theoremL.py`). Theorem L is an open `p`-adic condition: it prunes curves, not
   profiles. Every curve of genus `<= 1` found so far fails it at 2, except the degenerate coincidence lines.
   `written proof + exact computation, unrefereed`.
4. **[geom] Census cross-check (task 4).** The six conics are, up to the transposition `S <-> D`, the rotation
   `(S, D) -> (-S, -D)` and conjugation, the two `7f` records over `Q(sqrt 3)` of
   `search/low-degree/census.json` (`C_A^+` and `C_C^-`, exact). `computer algebra`.
5. **Literature-track reading (BCGP).** Open: I could not decide whether the free `(Z/2)^3` actions lift
   unmixed to `H1 x H2` (§5 states the test and what a lift would give).
6. Both referee corrections are applied to `REPORT.md` (§6).

No new magic square was found; no search for one was run.

## 1. The components over the six conics

`conic_components.sage` factors `Q_X(4V^2, S, D)` (`X = A, B, C`, `V^2 = (u1^3-1) u2 (u2^3-1)`, `S`, `D` the
bidegree-`(2,2)` forms of `REPORT.md` §1) over `Q(zeta12)`: bidegree `(8,8)` = `(1,1) + (1,1) + (3,3) + (3,3)`,
all four of geometric genus 0. Branches over the eight branch lines (output `data/conic_components.out`,
`data/conic_components.json`); for the first `(3,3)` factor of `Q_A`:

| `u1` | branches `(u2, e1, e2, m)` |
|---|---|
| `oo` | `(0,1,1,0)` twice, `(w,1,1,(2,1,0))` |
| `1` | `(1,1,1,0)` twice, `(w^2,1,1,(2,1,0))` |
| `w` | `(w,1,1,0)` twice, `(1,1,1,(2,0,1))` |
| `w^2` | `(w^2,1,1,0)` twice, `(0,1,1,(2,0,1))` |

No branch lies over a branch value of one coordinate only. The arithmetic genus of a `(3,3)` curve is 4, and the
four nodes at the matching crossings account for it. By the genus formula of `REPORT.md` §2.1,
`2g - 2 = 4(-2 + 4 * 1/2) = 0`. The other five `(3,3)` curves have the same shape with the non-matching crossings
of the graph they accompany (`(oo,w), (1,w^2), (w,1), (w^2,0)` for the one above, which are those of the first
graph of `Q_A`). `C_X^+` and `C_X^-` have the same image in `P^1 x P^1` (it only sees `m^2`), so the 16 genus-one
components over `Q_X` (8 from the graphs, 8 from the `(3,3)` curves) lie over the two conics together; the
referee's count, four further components over each conic, is consistent with this (which conic each component
lies over was not computed).

## 2. Bidegree `(a, b)`, both at least 2

**Set-up.** `a = deg x1`, `b = deg x2` on the normalisation `C`; the image is `F(u1, u2) = 0` with
`deg_{u2} F = a`, `deg_{u1} F = b`. A *profile* lists, over each branch value, the branches of `C` with their
local degrees (`REPORT.md` §2.1).

**Necessary conditions** (`orbifold.profiles`, `scripts/orbifold.py`):
- fibre sums `a`, `b`; Riemann-Hurwitz: ramification over branch values `<= 2a - 2 + 2g(C)`, resp. `b`;
- weight `w <= 2 - 2g(C)`;
- **`delta`-bound** (new): branches through the same crossing with multiplicities `mu_i = min(e1, e2)`
  contribute at least `sum mu_i(mu_i-1)/2 + sum_{i<j} mu_i mu_j` to `delta`, and
  `delta <= (a-1)(b-1) - g(C)`. Every crossing lies in one `u1`-fibre, so the bound is additive and prunes the
  enumeration.

**Linear sieve** (`scripts/sieve.py`, exact over `Q(w)`): at a crossing `(beta, beta')` with branches
`(e1, e2)`, `F(beta, u2)` is divisible by `(u2 - beta')^(sum e1)`, `F(u1, beta')` by `(u1 - beta)^(sum e2)`, and all
partial derivatives of order `< sum mu_i` vanish there. These are linear in the coefficients of `F`. A profile
whose system has only the zero solution is impossible. Check: the six `(3,3)` curves of §1 pass, each with a
one-dimensional solution space (the curve itself).

**Exact decision** (`scripts/decide.sage`). One-dimensional solution space: the unique curve is factored and
analysed (genus, branches, `w`, lifts). Pencil `F0 + t F1`: if `F0`, `F1` share a factor, no member is
irreducible of full bidegree (excluded). Otherwise a curve with the profile is a special member. The general
member is analysed, as a check: a surface of general type is not covered by curves of genus `<= 1`. The special
members are `t = oo` and the roots of: the eliminant of the singular scheme of the total space with the general
singular points saturated away; the discriminant of the tangent cone at each fixed singular crossing; the
discriminant and resultant conditions for a new multiple root on each branch line; leading coefficients.
**Gap:** if the general member has a fixed singular point off the crossings, the tangent-cone step there is not
implemented, so such pencils are counted as *open* (`WARN` in the logs).

**Results for `7f`** (`data/profiles_ab_7f.out`, `data/decide_7f.out`):

| `(a,b)` | `g(C)` | profiles | pass sieve (by dimension) | decided, no curve | open |
|---|---|---|---|---|---|
| `(2,2)` | 1 | 0 | – | all | – |
| `(2,2)` | 0 | 193 | 93 (54 x 1, 39 x 2) | 72 + 100 failing the sieve | 21 pencils |
| `(2,3)` | 1 | 0 | – | all | – |
| `(2,3)` | 0 | 612 | 336 (108 x 1, 228 x 2) | 240 (48 pencils with a fixed part) + 276 failing the sieve | 96 pencils |
| `(3,2)` | 0 / 1 | 612 / 0 | 336 (108 x 1, 228 x 2) / – | 240 (48 pencils with a fixed part) + 276 failing the sieve | 96 pencils |
| `(2,4)` | 0 / 1 | 160 / 0 | 160 (dimensions 2 to 6) / – | 0 | 160 |
| `(3,3)` | 0 / 1 | 10,289 / 0 | 6,530 (4114 x 1, 1654 x 2, 762 x `>= 3`) / – | 0 | 6,530 (including the 6 known curves) |
| `(4,2)`, `(3,4)`, `(4,3)`, `(4,4)` | | not enumerated | | | |

The enumeration has the same counts for `7a` (`data/profiles_ab_7a.out`, stopped after `(3,2)`); its sieve
differs (73 and 296 survivors for `(2,2)`, `(2,3)`). Nothing on `7a` was decided.

Status: `computer algebra, unrefereed`. The `delta`-bound and the sieve are elementary (written above); the
special-member argument for pencils is a written argument, unrefereed.

**Geometry-track input (route 2 of `REPORT.md` §2.4).** The geometry track reports no symmetric differential on
the resolved `7f` for `m <= 15`; the 16 points `1/4(1,1)` alone kill every invariant form in that range. That
route to a degree bound is closed in that range.

## 3. Theorem L as a filter

On `Km(E1 x E2)` the plane map is `(m:S:D) = (2V : S(u) : D(u))`, `S = z^2 t0 - z t2`, `D = -z t0 + z^2 t2`
(`z = zeta6`), so `S = D = 0` iff `t0 = t2 = 0`. The eight intersection points of these two `(2,2)` curves are:
- the four matching crossings `(oo,0)`, `(1,1)`, `(w,w)`, `(w^2,w^2)`, where `V = 0` too, so they are base
  points of the plane map;
- `(u1, u2) = (-2 lam, -lam/2)`, `lam^3 = 1`, with `V^2 = -81 lam/16 != 0`.

Groebner basis `[3u1 + 8u2^4 - 11u2, 8u2^6 - 7u2^3 - 1]` (`theoremL.py`, `data/theoremL.out`). None of the three
points is on a branch line. By Theorem L (`seven/marks/PART2.md` §2) a rational board lies 2-adically within
`1/8` and 3-adically within `1/3` of `(1:0:0)`, so its `(u1, u2)` lies in a small neighbourhood of one of the
three points (over the completions of the field of definition). Since this is an open condition it gives no
constraint on profiles. On curves:
- the 16 conics over `Delta = 0` fail at 2 (`Delta(1, s, d) = -3 + 4(...)` is a unit);
- the six conics fail at 2 (`C_A^+(1, s, d) = 1 - sd - (sqrt3/2)(s - d)` is a unit for `|s|, |d| <= 1/8`; the same
  for `C_B`, `C_C`), and so do the 48 genus-one components over them;
- `m = 0` fails;
- only the coincidence lines `S = 0`, `D = 0`, `S + D = 0`, which are degenerate, pass.

## 4. Census cross-check

`crosscheck_conics.py` rebuilds the census forms from `conic_matrix_exact`. The two `7f` records over
`Q(sqrt 3)` are exactly `C_A^+` and `C_C^-`, both with genus 1 and `B = 4` (`data/crosscheck_conics.out`). The
transposition `S <-> D` maps `C_A^+` to `C_A^-` and `C_C^+-` to `C_B^+-`, and conjugation exchanges the signs, so
all six conics are census curves. The earlier claim that they are new is withdrawn (corrected in `REPORT.md`
§2.3).

## 5. Do the free `(Z/2)^3` actions lift to `H1 x H2`? (open)

Each admissible Fano structure `L` gives a free `H_L ~ (Z/2)^3` acting on `X_A = 7f` by sign changes
(`seven/campedelli/REPORT.md`, Proposition 1). It lifts to an *unmixed* action on `H1 x H2` normalising `G` iff
it preserves both fibration classes `F1`, `F2` (an automorphism preserving the two isotrivial fibrations lifts to
the minimal realisation; one exchanging them would be mixed).

The whole sign group `(Z/2)^6` does not preserve `F1`. Its orbit of a fibre is the full preimage of the plane
curve `Gamma_c` under it. If that preimage consisted of fibres, then `pi^* Gamma_c . F1 = 0`, contradicting
`pi^* H . F1 > 0`. So the question is whether the index-8 subgroups `H_L` do.

If one does, the quotient `(H1 x H2)/Gamma` (`|Gamma| = 128`) has 3 nodes and **2 points `1/4(1,1)`** (24/8 and
16/8; a free action has no fixed point on a smooth rational `(-4)`-curve, so the 16 of them fall into two orbits). The numbers are consistent with the Campedelli surface: `K^2 = 8*64/128 - 2 = 2`, and
`e = 256/128 + 3*3/2 + 2*7/4 = 10`. So it would lie outside BCGP's node-only classification and would have to
appear in the Bauer-Pignatelli classification of minimal product-quotient surfaces with `p_g = 0` (basket
`{3 x 1/2(1,1), 2 x 1/4(1,1)}`, two curves of genus 9). I have not checked that table.

The test: compute the plane image `Gamma_c` of a fibre `u1 = c`, the components of its preimage in
`P^1 x P^1`, and which sign changes carry the fibre to a fibre. That is a short exact computation, not run.

## 6. Corrections applied to `REPORT.md`

1. Fibres (Outcome 2): "four fibres of multiplicity 4" now refers to the singular quotient `X'`. On the
   resolution the fibres contain exceptional components of multiplicity one.
2. `7b` (Outcome 4, §3.3): the genus of the branch curve rules out splitting the branching between two factors
   after an isogeny. It does not rule out product domination by other means. The halves carry four genus-five
   components.
3. §2.1(a): a genus-0 curve over a rational `C` has `w < 2`, for example two points of order 2. (c): incidence
   with a singular point does not imply `m != 0`.
4. §4 and Outcome 5: Bombieri-Lang alone, or a uniform bound per twist alone, does not give finiteness.
5. §2.3: the six conics are census curves, and the degree-3 step is now the exact gcd (also found by the
   referee). Further, over each conic four of the eight genus-one components have both degrees `>= 2`.

Also fixed in passing (`sections.py`):
- the `7f` Moebius-map deduplication compared string forms of algebraic numbers and double-counted (82/38
  instead of 60/16; now numeric keys, 60/16 as in `graphs_fast.py`);
- for `7a` `(1,3)` every discriminant has the factor `lambda` (the degenerate `f = u`). After removing it the
  three conditions read `lambda = r^2 - 1 = 4r^2 + 4r = 4r^2 - 4r`, which have no solution.

## Reproduce

From the repository root, `nice -n 19` and `timeout` throughout. The JSON files used by `decide.sage` are kept
outside the repository (bulky); `profiles_ab.py` regenerates them.

| Script | What | Time |
|---|---|---|
| `sage seven/hourglass/scripts/conic_components.sage` | §1: factors over `Q(zeta12)`, branches, lifts | 20 s |
| `.venv/bin/python seven/hourglass/scripts/profiles_ab.py 7f 400` | §2: enumeration + sieve, writes `data/profiles_ab_7f.json` | 25 min to `(3,3)` |
| `sage seven/hourglass/scripts/decide.sage 7f "7f (2,2) genus 0" ...` | §2: exact decision (run next to the JSON) | `(2,2)`, `(2,3)`, `(3,2)` together: 13 min |
| `.venv/bin/python seven/hourglass/scripts/theoremL.py` | §3 | 5 s |
| `.venv/bin/python seven/hourglass/scripts/crosscheck_conics.py` | §4 | 5 s |
| `.venv/bin/python seven/hourglass/scripts/sections.py 7f` (or `7a`) | `(1,d)`, `d <= 3`, exact | 10 min |

## State for resumption

**Complete:**
- the referee corrections in `REPORT.md`;
- the 24 components (§1);
- the census cross-check (§4);
- the Theorem L points (§3);
- for `7f`: enumeration plus sieve up to `(3,3)`, without `(4,2)`;
- the exact decision of `(2,2)`, `(2,3)`, `(3,2)` except the open pencils.

**Half-done, with pointers:**
- Surviving profiles: `data/profiles_ab_7f.json`, written by `profiles_ab.py` (about 0.5 MB, so not kept in the
  repository; a copy is in the track's private notes; regenerate with the command above). Keys `"7f (a,b) genus g"`;
  each survivor has its points, weight, solution dimension and a basis.
- Decision logs: `data/decide_7f.out` (the private `decide_7f.json` lists every curve found; none). The open
  pencils are the `WARN #n` lines (index into the survivor list of that key).
- Not started: `(3,3)` through `decide.sage` (about 5,800 survivors of dimension `<= 2`; about an hour on one
  core, so run it in batches); `(2,4)` and `(3,3)` survivors of dimension `>= 3` (need a two-parameter version);
  enumeration of `(4,2)`, `(3,4)`, `(4,3)`, `(4,4)`. At 400 s per case these probably need the `delta`-bound
  applied inside the fibre options before the product.
- `7a`: enumeration up to `(3,2)` (`data/profiles_ab_7a.out`); `sections.py 7a` gives the `(1,d)` data (16
  graphs with lifts of genus `<= 1`: one with `w = 0`, whose 16 lifts are `(-2)`-curves; two with `w = 1`; 13
  with `w = 2`). Nothing written up; the plane map is `(m:S:D) = (-2Y : -(p+q)(pq-1) : (p-q)^2)`,
  `Y^2 = (p^3-p)(q^3-q)`, from `seven/marks/REPORT.md` Proposition 1 and the isogeny of `REPORT.md` §3.2.
- Dropped: the twist sieve (task 2 of the round). Notes for it: the board's class `xi_P` is the Kummer class of
  `(W^4, s^2, t^2)` at its point. Ramification at `p >= 5` needs `p | Delta` (quarter points; the conic is tangent
  to six kept cell lines with constants in classes 1 and 3, so `p = +-1 mod 12`) or
  `p | gcd(m,S) gcd(m,D) gcd(m,S+D)` (nodes; `-1` must be a square, so `p = 1 mod 4`). Checked only by
  hand; unrefereed.

**Next, by expected value:**
1. Run `decide.sage` on the `(3,3)` survivors of dimension `<= 2`, in batches. It is the first bidegree with
   known curves, so it tests the method and is the likeliest place for new ones.
2. Implement the tangent-cone step at fixed singular points off the crossings and close the 213 open pencils
   of `(2,2)`, `(2,3)`, `(3,2)`.
3. The fibration test of §5, a short exact computation that settles the BCGP question.
4. A degree bound for curves with both bidegrees `>= 2`. Nothing found so far suggests one.
