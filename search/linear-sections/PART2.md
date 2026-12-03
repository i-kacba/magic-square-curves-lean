# Linear sections, part 2 (wound down)

Continuation of `REPORT.md` (refereed: `reviews/linear-sections/REPORT.md`). The theorems of part 1 are now named
**LS-plane** (conics), **LS-P3** (curves of degree 4 spanning a `P^3`), **LS-cubic** (no twisted cubics) and
**Proposition LS-P4** (span `P^4` with a net of quadrics). Status labels as in the repository README.

## Outcome

1. **Corrections from the referee, applied.**
   - The genus-one components over five-tangent conics (kind K of LS-P3) have the model `z_i^2 = kappa_0 f_i`,
     not `z_i^2 = f_i`. Here `f_i` is the restriction of a transversal cell form and `kappa_0` is the class of the
     constant of one tangent cell. The old model was the twist by `kappa_0`. It had the same Jacobian and ranks,
     but different real and local points. The generator (`pencils.py`) records `kappa_0` and `component_model_forms`.
     `pencils.json` and `curves.json` were regenerated; `curves.json` now carries the corrected models (field
     `model_over_Q`). `check_jacobians.py` was rerun on the corrected models with 0 mismatches.
   - The `K`-points of part 1's side result were re-checked on the corrected models: `7d`, `7e` and `7h` over
     `Q(sqrt 2, sqrt 3)`. The ranks there (1, 2, 3) are now certified independently: eclib's `mwrank` agrees with
     PARI on every twist and gives generators of positive height (`check_ranks.py`, `check_ranks.json`).
     Status: computer algebra.
   - Orientation: Michaud-Rodgers' hourglass releases `(-1,1), (1,-1)`; the canonical `7f` releases `(-1,-1), (1,1)`.
     The two are related by the sign change `D -> -D`. This is stated in `REPORT.md`, outcome item 1 and Table LS-plane.
   - Renaming: `REPORT.md`, the scripts and the `completeness` texts of `curves.json` use the new names.
2. **Span `P^4` with a web of quadrics (`s = 4`): open.** What is proved and what the computation reached is in
   section 1. Rational normal quartics are reduced to finitely many explicit polynomial systems; the census of
   those systems was interrupted by the wind-down. Elliptic normal quintics are reduced only structurally.
3. **Completed before the wind-down** (from the dropped items; they finished, so they are reported):
   - *The plane case for eight and nine cells.* The independent Gröbner check of LS-plane ran on all charts of
     `8a`, `8b`, `8c`, `9a`: **229 of 229 agree** with the prediction (`planes_groebner_8a.jsonl`,
     `planes_groebner_8b.jsonl`, `planes_groebner_8c.jsonl`, `planes_groebner_9a.jsonl`). Together with the 253
     seven-cell charts, LS-plane is now checked independently for every configuration. Status: computer algebra.
   - *`Q(sqrt 3)`-points on Bremner's configuration.* The genus-one lift of Carlson's conic on `7b` has a
     `Q(sqrt 3)`-point. Its rank over `Q(sqrt 3)` is 2: the twists by 1 and 3 each have rank 1 by both PARI and
     `mwrank`. So there are **infinitely many magic squares over `Q(sqrt 3)` whose seven `7b` cells are squares in
     `Q(sqrt 3)`**. Example, at `s = -21 + 12 sqrt 3` in `carlson_7b_qsqrt3.sage`, entries listed by the nine
     cells, the seven `7b` cells first:

     | cell | entry | square root |
     |---|---|---|
     | `(-1,1)` | `759664 - 438592 sqrt 3` | `616 - 356 sqrt 3` |
     | `(0,-1)` | `2556736 - 1476128 sqrt 3` | `1132 - 652 sqrt 3` |
     | `(0,0)` | `3140032 - 1812896 sqrt 3` | `1252 - 724 sqrt 3` |
     | `(0,1)` | `3723328 - 2149664 sqrt 3` | `1364 - 788 sqrt 3` |
     | `(1,-1)` | `5520400 - 3187200 sqrt 3` | `1660 - 960 sqrt 3` |
     | `(1,0)` | `6103696 - 3523968 sqrt 3` | `1748 - 1008 sqrt 3` |
     | `(1,1)` | `6686992 - 3860736 sqrt 3` | `1828 - 1056 sqrt 3` |
     | `(-1,-1)` | `-406928 + 234944 sqrt 3` | (free) |
     | `(-1,0)` | `176368 - 101824 sqrt 3` | (free) |

     The nine entries are distinct and non-zero, and all eight line sums equal `9420096 - 5438688 sqrt 3` (checked
     exactly). This is not a board over `Q`, so it is not a candidate in the sense of the prize. Bremner II has
     eight-square families over `Q(sqrt 3)`, but with the centre released; this family has the centre square, on
     the configuration of the Bremner-Sallows square. Status: computer algebra (exact arithmetic in `Q(sqrt 3)`;
     rank by PARI and mwrank).
   - *The `7d` quintic of `seven/marks/PART2.md` and the quotients track.* It is rational and lifts to `7d` with
     `r = 3`, `B = 4`, so its lifts are genus-one curves of degree 20, not elliptic quintics.

No new magic square over `Q` was found.

## 1. The case `s = 4` in `P^4`

For a curve spanning `P^4` on a seven-cell surface, `s` is 3 or 4 (`s <= 2` puts a surface into a `P^4` section).
The case `s = 3` is Proposition LS-P4 of part 1: such curves lie over lines or over conics tangent to four cell lines.
For `s = 4` the four restricted quadrics are independent; there is no pair structure. The relevant curves are
rational normal quartics (RNQ: degree 4, genus 0) and elliptic normal quintics (degree 5, genus 1).

**Lemma Q1 (grid lines, root degree 4).** Let `x_c = q_c(t0, t1)` be binary quartics without common zero whose plane
image is not a line, and let `g = (g1, g2, g3)` be a grid line in `A` with middle cell `g2`. Then either
- (A) `(q_g1, q_g2, q_g3) = h p(a, b)`, with `h` quadratic and `(a, b)` a basis of linear forms; or
- (B) `(q_g1, q_g2, q_g3) = p(a, b)`, with `a, b` coprime quadratic forms.

Here `p = (a^2 + 2ab - b^2, a^2 + b^2, -a^2 + 2ab + b^2)`. *Proof:* as Lemma T2 of part 1. The gcd `h` of
`q_g1 +- i q_g3` has degree 0, 2 or 4, and degree 4 makes the three cells proportional (line image). In case (A)
the curve meets the nodes over the triple point of `g` at the roots of `h`. *Status: written proof, unrefereed.*

**Normal form.** Take two grid lines `g, g'` of `A` sharing the cell `c0` and compare the two expressions of `q_c0`.
A common root of `h_g` and `h_g'` would be a base point. This leaves the cases AA, AB, BA and BB, each a finite
list of polynomial systems over `Q(zeta_8)`:
- in AA, `h_g' = p_k(t0, t1)` and `p_k'(a', b') = h_g`;
- in AB and BA, the four linear factors of `h p_k` are split over `a' - s1 b'` and `a' - s2 b'` (four ways);
- in BB, the ramification points of `(a : b)` are moved to `0, infinity`. Then `a, b` are even and three normal
  forms remain, with the splits `P0` (and its order swap) and `P+`. In `P0` birationality requires an odd `w`.

The two remaining cells give "`sum alpha q_b^2` is the square of a binary quartic". Rabinowitsch conditions remove
exactly the base-point and dependent-pair solutions. All of this is in `quartics_p4.py`, which generates 42
systems per configuration. *Status: written reduction, unrefereed; implemented.*

**What the computation reached (interrupted by the wind-down).**
- A census over `F_40961` (`p = 1 mod 8`) was started for all configurations. Before the stop it finished only
  the 6 AA systems of `7a` and `7e`, all inconsistent. No result file was kept.
- Timing over `F_p`: systems with at most 14 unknowns finish in about 5 s. The systems with two affine root
  charts (AA, AB, BA in chart `11`) and BB `P+` have 15 unknowns; they do not finish in 240 s, not even after
  eliminating `mu` and the Rabinowitsch variable.

So this route needs a smaller formulation first (below). **Status of RNQs on seven-square surfaces: open.**

**Structural reductions (written arguments, unrefereed).**
- *Plane images of an RNQ.* By `2e = 2^r d` they are a conic with `r = 2`, a rational plane quartic with `r = 1`
  and two odd places, or a rational octic with `r = 0`.
  - The conic case does not occur: the census of `search/low-degree/` lists every conic lift of degree 4, and the
    only rational one (`7g`) spans a `P^3`.
  - For the quartic case, a count of the lines with even contact gives at most 4 even and 2 odd cell lines when
    the singularities are nodes and cusps (bitangents, tangents from cusps, lines through two cusps, tangents from
    a node). That is fewer than 7, so this case does not occur for seven cells. Tacnodes and triple points are not
    covered.
  - So an RNQ on a seven-square surface lies, apart from those exceptions, over a rational plane octic touching
    all seven cell lines with even contact.
- *Linkage to the K3 pieces.* If `e_d` is not in the span `L` (true for at least two cells), projection maps `C`
  isomorphically into `X_(A - d) cap L'`. That is a hyperplane section of the six-cell K3 surface. The residual
  curve `T = H - C'` again has `T^2 = -2` and `H.T = 4`. So RNQs on `X_A` are exactly the smooth rational
  quartics on the K3 surfaces `X_(A - d)` along which `l_d` is a square, a finite problem in their Picard
  lattices (`surfaces/picard/k3_lattices.json`).
- *Elliptic quintics.* The analogue of Lemma Q1 holds with divisors on the curve: `div(x_g1 + i x_g3)` and
  `div(x_g1 - i x_g3)` share an effective part of odd degree (1 or 3). So an elliptic quintic passes through a
  node over every triple point of `A`. By linkage in the complete intersection `X_(A - d) cap L'` (degree 8,
  arithmetic genus 5), its projection is residual to a curve `T` of degree 3 and arithmetic genus 0 on the K3
  `X_(A - d)`: a twisted cubic, a conic plus a line, or three lines. Hence it is a member of the elliptic pencil
  `|H - T|` on that K3 along which `l_d` is a square. No example is known. The `7d` quintic is not one (item 3).
  **Status: open.**

## State for resumption

**Complete (part 1 and this part).**
- LS-plane: refereed; independently checked on all 482 charts of all configurations.
- LS-P3: refereed; component models corrected, Jacobians checked by point counts, ranks over the fields of
  definition by PARI and, for the `Q(sqrt 2, sqrt 3)` records and the `7b` `Q(sqrt 3)` record, also by `mwrank`
  (`check_ranks.py`).
- LS-cubic: refereed.
- Proposition LS-P4 (`s = 3`): written, unrefereed.
- The `Q(sqrt 3)` family on `7b`: computer algebra.

**Half done.**
- RNQs (`s = 4`):
  - Lemma Q1 and the normal form are written. `quartics_p4.py` generates all 336 systems: 8 configurations
    times 42.
  - The `F_40961` census stopped after the 6 AA systems of `7a` and `7e` (no result file kept; rerun from the start).
  - Recommended next step: shrink the 15-unknown systems before any further census. For a remaining cell `c'`,
    write `l_c' = alpha l_g1 + beta l_g3 + gamma l_x` with `x` a cell of `g'`. Then
    `(w - sqrt(gamma) q_x)(w + sqrt(gamma) q_x) = h^2 (alpha p1^2 + beta p3^2)`. So `w +- sqrt(gamma) q_x` are
    complementary sub-products of eight explicit linear factors (36 splittings) times a scalar. That replaces the
    five unknowns of `w` by one scalar and a finite choice, at the price of the field `Q(zeta_8, sqrt(gamma), ...)`.
  - The alternative is the K3 route above: enumerate the degree-4 `(-2)`-classes of the six-cell K3 lattices and
    test whether `l_d` is a square.
- Elliptic quintics: only the structural reduction; next would be the twisted cubics and conic-plus-line curves
  on the six-cell K3 surfaces (the method of LS-cubic, with one remaining cell instead of two).
- Dropped and not started: the degree 5 and 6 survey; the comparison with the Picard track's Proposition G1 for
  `7b` and `7f`. A first reading: G1's survivors are exactly the Galois-stable curves of part 1 over `S = 0`,
  `D = 0`, `S = D`, but the classes were not compared.

**How to rerun** (from the repository root; `SINGULAR` is the Singular executable; jobs over 10 minutes on the
remote machine in batches of at most 30 minutes):

| command | what |
|---|---|
| `.venv/bin/python search/linear-sections/pencils.py` | LS-P3 records with corrected models (5 min) |
| `.venv/bin/python search/linear-sections/check_jacobians.py` | Jacobians by point counts (1 min) |
| `MWRANK=mwrank .venv/bin/python search/linear-sections/check_ranks.py` | `mwrank` certificates (`Q(sqrt 2, sqrt 3)` records, `7b` over `Q(sqrt 3)`) |
| `.venv/bin/python search/linear-sections/make_curves.py` | `curves.json` |
| `SINGULAR=Singular python search/linear-sections/planes_groebner.py 8a` (also `8b`, `8c`, `9a`) | resumable plane check, appends to `planes_groebner_<config>.jsonl` (about 1 min each) |
| `sage search/linear-sections/carlson_7b_qsqrt3.sage 30` | the `Q(sqrt 3)` point and Simon's bounds on `7b`; writes `carlson_7b_qsqrt3.json` |
| `SINGULAR=Singular .venv/bin/python search/linear-sections/quartics_p4.py modp 40961 7a ...` | RNQ census (resumable; the 15-unknown systems need the reformulation first) |
| `SINGULAR=Singular python search/linear-sections/quartics_p4.py exact 7a ...` | the same over `Q(zeta_8)` |
