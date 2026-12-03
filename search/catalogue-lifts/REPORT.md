# Lifts of the catalogued curves to the seven- and eight-square surfaces

Track `catalogue-lifts` (Stage III). Status labels as in the repository README. Coordinates `(m:S:D)`, cells
`(i, j)` with forms `l_c = m + iS + jD`; board pictures (`X` = square required, rows of the board separated
by `/`) and configuration names `6a`…`9a` as in `surfaces/invariants/NAMES.md`.

## Outcome

**No new magic square. The lead is closed: no curve of the catalogue has a lift of genus at most one to
a seven- or eight-square surface that carries a non-degenerate rational board.**

1. **An exact, validated routine** (`lifts_core.py`): plane curve and cell set `A` → geometric genus
   `g_B`, singular points and their branches, the contact order of each of the nine cell forms at every
   place over the cell lines and the singular points, the exact Kummer rank `k` (including the
   unramified part that comes from 2-torsion of the Jacobian, decided by Riemann–Roch over `Q`), the
   branch number `b`, the lift genus `1 + 2^k (g_B − 1) + 2^(k−2) b`, the number of components and their
   field of definition. It reproduces every published number we were given (§2) and agrees, record by
   record, with the two independent implementations of `search/low-degree` on all 328 line records and
   all 38 rational-conic records of their censuses (branch number, rank, genus, field), and with their
   orbit counts (lines: 56 / 8 / 1 orbits for seven / eight / nine cells; conics: 35 / 3). *Computer
   algebra, exact.*
2. **The full table** `lifts.json`: 107 board orbits of geometrically integral plane curves over `Q`
   (one representative each) × all 130 cell sets with 9, 8, 7 or 6 cells, 13,910 records. All counts in
   items 4 and 6 refer to these 107 representatives. The geometric catalogue has two more kinds of
   curve, not in the table. One is the member `p = 1` of both even families, which splits over `Q(ω)`
   into two conjugate conics (§6; included, it changes the counts 127 → 131 and 239 → 242). The others
   are the seven relation curves of degree 8 to 25 (plane genus 3 to 16); exact bounds in §3 show that
   none of them can give a hit or a near miss. The curves are the 115 entries of
   `prior/heights/curves.json`, the 60 non-cell lines through two crossings, the special members of the
   two even families, and the conics and the bicuspidal quartic of `search/low-degree`. Images under the
   board group follow by relabelling. *Computer algebra, exact; conditional only on the genus rule C1
   (written proof, independently refereed: `reviews/low-degree/REPORT.md`, Theorem C1).*
3. **The C9 lead fails** (§4). For each of the 61 quartics with exactly one non-square cell `c0`, the lift
   to the eight-square surface without `c0` has genus **5** (the two rational quartics), **9** or **17**
   (the six genus-one quartics), 25 (genus two) and 33 or 65 (genus three); the least genus over the
   seven-cell sets avoiding `c0` is the same except for seven genus-three quartics (65 → 33). Every node
   of the rational and genus-one quartics sits on a crossing of cell lines with both branches transverse;
   a node on a triple point ramifies on every seven- and eight-cell surface, and a node on a double
   crossing is unramified only on the seven-cell set omitting both of its cells, which then keeps the
   non-square cell `c0`. *Computer algebra, exact, conditional on C1.*
4. **Every lift of genus at most one on seven or more cells** of the computed curves (§5; the geometrically
   integral plane representatives over `Q`; the `p = 1` member, which splits into conjugate conics over
   `Q(ω)`, is treated in §6 and carries no non-degenerate rational point): 127 orbits of (curve, cell set);
   131 if the conjugate conics of that split member are included (three more seven-cell and one more
   eight-cell genus-one orbit, all over `Q(ζ₁₂)`, independent count in `reviews/catalogue-lifts/`).
   52 lie on degenerate lines (cell lines and equal-entries lines: 41 / 9 / 2 on seven / eight / nine
   cells); the other 75 (36 on lines, 38 on conics, 1 on a quartic; 70 on seven and 5 on eight cells)
   all have a non-square relation constant:
   their components are defined only over `Q(sqrt 2)`, `Q(sqrt 3)`, `Q(i)`, `Q(sqrt −2)`, `Q(sqrt 6)` or a
   biquadratic field, so by Proposition C2 of `search/low-degree` they carry no rational board with non-zero
   `A`-entries over a smooth point of the curve where all kept entries are non-zero. All of them were
   already found by `search/low-degree`;
   none of the quartics, cubics or relation curves of the earlier attack has a lift of genus at most one on
   seven or eight cells. *Computer algebra, exact, plus Proposition C2(c) (written proof, independently
   refereed in `reviews/low-degree/REPORT.md`).*
5. **The two even families** (§6). `F_p = p² Q2 + p Q1 + Q0` with discriminant in `p` equal to
   `48 ∏ l_c` resp. `−16 ∏ l_c` (eight non-centre cells): an identity. So on the eight-square surface `8c`
   (centre free) the parameter `p` is a rational function over `Q(sqrt 3)` resp. `Q(i)`, and `8c` is
   fibred over these fields by the lifts of the members. The general member is a smooth quartic of genus 3
   with the eight non-centre cell lines as bitangents; its lift is unramified with `k = 5`: four components
   of genus **65**, two in each fibre; the fibration factors through the conic `w² = p(p − 2)` resp.
   `w² = p(5p − 2)`. Singular members lift to genus 9 (`J0`, `J1`, `2m⁴ − m²(S²+D²) + S²D²`), 17, 25, 65,
   and to genus 1 only for the conic `m² = S² + D²` (over `Q(sqrt 2, i)`) and for the two conjugate conics
   of the split member `p = 1` (over `Q(ζ₁₂)`; its rational points satisfy `m² = S² = D²`, so they are
   degenerate). Elementary consequences, proved:
   no rational point of a member with rational parameter of the first family (`J0` included) has its eight
   non-centre cells non-zero squares (3 would be a square), and on every real member of the second family
   (`J1` and `2m⁴ − m²(S²+D²) + S²D²` included) the product of the eight non-centre cells is `≤ 0`.
   *Identities: computer algebra, exact (Lean statements drafted); genera: computer algebra, conditional
   on C1; consequences: written proof, unrefereed.*
6. **Near misses** (§7): on seven cells, over the 107 representatives over `Q`, 46 orbits of (curve, cell
   set) have lift genus 3 and 193 have genus 5, 239 in all (no genus 2 or 4); the conjugate conics of
   the split member `p = 1` add one of genus 3 and two of genus 5 over `Q(ζ₁₂)` (242 in all); every one is on a line or conic of `search/low-degree` or on one of the two
   rational C9 quartics, and every one has components defined only over a quadratic or biquadratic field.
   So none is a Chabauty problem over `Q`: they carry no rational board with non-zero `A`-entries over
   smooth points. The least genus of a lift **defined over `Q`** of a non-degenerate catalogued curve to a
   seven-square surface is **7** (the relation curves `012`, `021` on `7b` and `7d`, and `102` on `7a`
   and `7g`; `prior/heights` had found the value 7), then 17 and 25. They carry no non-degenerate rational
   board (`PART2.md`). *Computer algebra, exact.*
7. **Defect in `prior/heights/curves.json`** (another track's file; reported, not changed): for 38 of the
   76 omission entries (23 corner, 15 side: `omit0-*`, `omit1-*`) the field `omitted_cell` is the earlier
   attack's cell, not the non-square cell of the transformed equation stored in the file; e.g. the only
   non-square restriction of `omit0-quartic-7` is at `(−1, 1)`, not `(−1, −1)`. Our tables use the true
   cell (`Curve.nonsquare_cells()`, also stored in `curves_data.json`). The `omit4-*` entries are correct.

## 1. Method

**Genus rule (C1).** For a geometrically integral plane curve `B` with normalisation of genus `g_B` and a
cell set `A`, let `V_A` be the subgroup of `Qbar(B)^*/squares` generated by the ratios `l_c/l_c0`
(`c ∈ A`), `k = dim V_A`, and `b` the number of geometric places where some element of `V_A` has odd
valuation. Every geometric component of the preimage of `B` in `X_A` has degree `2^k` over `B` and genus
`1 + 2^k(g_B − 1) + 2^(k−2) b`, and there are `2^(|A|−1−k)` of them (earlier attack, [PART5 §3][p5],
refereed there; `search/low-degree/REPORT.md` §2, Theorem C1, refereed in `reviews/low-degree/REPORT.md`).
A cell line in `A` that contains the curve
is dropped (its coordinate vanishes on the reduced preimage).

**Computing `k` exactly.** Identify `V_A` with the even subsets `E ⊆ A`, `E ↦ f_E = ∏_{c∈E} l_c / m^{|E|}`.
The parity map `E ↦ (v_P(f_E) mod 2)_P` has rank `k_div`. For `E` in its kernel, `div f_E = 2 D_E`, and
`f_E` is a constant times a square in `Qbar(B)` iff `D_E` is principal; we decide this by Riemann–Roch
over `Q` (`L(−D_E) ≠ 0`; principality of a degree-0 divisor over `Qbar` and over `Q` agree), and then
`f_E = κ_E h_E²` with `h_E ∈ Q(B)`, `κ_E ∈ Q^*`. So `k = (|A| − 1) − dim{E : D_E principal}`. The
difference `k − k_div` comes from 2-torsion; it is non-zero for instance on `J0`, `J1` (`k_div = 2`,
`k = 3`) and on the general members of the even families (`k_div = 0`, `k = 5`). This is exactly the
point of the warning in the bulletin of 17:52 ("an even divisor need not be twice a principal one"):
the routine never assumes it. The constants `κ_E` generate the field of definition of the components
(Proposition C2 of `search/low-degree`; C2(a), (c) refereed, C2(b) corrected to the smooth open where the
kept entries are units).

**Implementation.** Sage 10 function fields over `Q`: maximal orders, divisors of the nine cell forms,
Riemann–Roch spaces. A `Q`-place of degree `d` counts as `d` geometric places with the same valuations.
Absolute irreducibility of each curve of degree ≥ 2 is certified by a prime `p` with `F mod p` irreducible
over `F_p` and a smooth `F_p`-point (an `F_p`-irreducible curve that splits over `F̄_p` has only singular
`F_p`-points; a factorisation over a number field would reduce mod a prime above `p`). Singular points
are the minimal primes of the singular locus; the places above them are found by valuations of the
generators, and the multiplicity of a branch is the least order of a generator. Every curve is run on all
130 cell sets. No floating point. Curves over a number field (family members with irrational parameter):
`lifts_nf.py`, same algorithm, constants in `K^*/K^*2`, with three limitations: it does not certify
geometric integrality, it needs a valid projection in the chart `m = 1` (so it does not accept a cell line
or other degenerate input), and its list of non-square constants is a sample of at most six (the constant
rank it reports is exact under the geometric hypotheses; the sample need not determine the field).

## 2. Validation

`validate.py` (33 s), every published number reproduced:

| Curve | Cells | Published | Ours |
|---|---|---|---|
| `J0`, `J1` | 9 | 32 components of genus 9, `k = 3`, `b = 4` ([C5][p5]) | same |
| relation curves `012`, `021`, `102` | 9 | genus 89, `k = 5`, `b = 15` | same |
| same | least over the 36 seven- / 9 eight-cell sets | 7 / 29 (`prior/heights/REPORT.md` §4.3 item 4) | 7 / 29 |
| corner-zero lines `m ± S ± D = 0` | 9 | genus 5 | 5 |
| side-zero lines `m ± S = 0`, `m ± D = 0` | 9 | genus 17 | 17 |
| centre line `m = 0` | 9 | 16 curves of genus 1 over `Q(i)` (Auel–Singer Prop. 3.3) | genus 1, 16 components, field `Q(i)` |
| `S = 0`, `D = 0` | 9 | 64 conics each | genus 0, 64 components |

Independent cross-check with `search/low-degree` (parametrisations and binary-form factorisation in
SymPy, plus a second Sage implementation for conics): all 328 records of `census_lines.json` and the 38
records of the rational conics of `census_conics_sage.json` agree with ours in `B`, `r`, genus and the
group generated by the relation constants (`crosscheck_lowdeg.py`: 366 agree, 0 differ); our orbit counts of genus-at-most-one (line, cell set) pairs
not on a cell line of `A` are 56, 8, 1 for seven, eight, nine cells, as in their Theorem L, and of (conic,
cell set) pairs 35 and 3, as in their Theorem K. Carlson's conic `3m² = 4(S² + SD + D²)` lifts to genus 0
on `7f`, `7h` and genus 1 on `7b`, `7d`, `7e`, `7g`, `8b`, `8c`, all over `Q(sqrt 3)`, as in
`surfaces/invariants/PART2.md` (3). The relation constants of all 172 seven-cell records of genus at most
one with a non-trivial constant lie in the groups `<−1, 2>` (`7a`), `<−1, 3>` (`7f`), `<−1, 2, 3>`
(others) predicted by Theorem F of `exotic/second/REPORT.md` (Corollary F1) — a consistency check of both.

## 3. The table

`lifts.json`: `g_B` per curve and, per curve, one record per cell set: `mask` (board picture of the cell
set, which determines it), `config` (name of its board orbit), `k`, `k_div`, `b`, `genus`,
`components` (geometric components of the preimage), `constants` (squarefree generators of the relation
constants; omitted when trivial), `field`, `k_Q` (rank over `Q(B)`; the preimage has `2^(|A|−1−k_Q)`
components over `Q`) and `vanishing_cells` (only when the curve is a cell line in `A`). `curves_data.json`: per curve the equation, degree, aliases (catalogue entries in the
same board orbit), status, `g_B`, the irreducibility prime, the non-square cells, the singular points
(orbit, multiplicity, cells through it, branches per point, place degrees) and every place over the cell
lines and the singular points with the contact orders of the nine cell forms. The branch places of a
record are the places whose contact orders are not all of one parity on its cell set. `summary.txt` lists
the least genus per curve and cell-set size and all tables of §§4–7.

**Images.** For a board symmetry `g` the lift of `g(B)` to `X_A` is the lift of `B` to `X_{g⁻¹A}`; every
cell set is run, so the records of all eight images are those of the representative with relabelled
cells. Orbits of (curve, cell set) pairs are counted under the stabiliser of the curve.

Least lift genus over the cell sets of each size, by family (full list in `summary.txt`):

| Curves | `g_B` | 9 cells | 8 cells | 7 cells | 6 cells |
|---|---:|---:|---:|---:|---:|
| degenerate lines: `S = 0`; `S = D`; `S = 2D`; cell lines (corner, side, centre) | 0 | 0; 5; 49; 5, 17, 1 | 0; 1; 17; 1, 5, 1 | 0; 0; 5; 0, 1, 0 | 0; 0; 1; 0, 0, 0 |
| 8 orbits of non-degenerate lines through two crossings | 0 | 5–49 | 1–17 | 0 (2 orbits), 1 (3), 5 (3) | 0–1 |
| 17 conics of `search/low-degree` (incl. `m² = S² + D²`) | 0 | 5–33 | 1–9 | 0–1 | 0–1 |
| the double conics `m² + 3S² = D²`, `5m² = S² + D²` | 0 | 65, 193 | 17, 65 | 17, 65 | 5, 25 |
| the two Wronskian cubics | 1 | 129 | 65 | 57 | 21 |
| `J0`, `J1`, `2m⁴ − m²(S²+D²) + S²D²` (all nine squares) | 1 | 9 | 9 | 9 | 3 |
| the two genus-3 quartics with all nine squares | 3 | 33 | 33 | 33 | 17 |
| 61 quartics with one non-square cell (§4) | 0–3 | 17–193 | 5–65 | 5–65 | 1–33 |
| relation curves `012`, `021`, `102` | 0 | 89 | 29 | 7 | 0 |
| bicuspidal quartic of `search/low-degree` | 1 | 33 | 9 | 1 | 1 |
| general members of the even families (`p = 5`) | 3 | 193 | 65 | 65 | 33 |

**Not computed.** `fam113276-p1-f0` (= `fam119883-p1-f0`), the member
`m⁴ + S⁴ + D⁴ − m²S² − m²D² − S²D²` at `p = 1` of both families: it is irreducible over `Q` but splits into
the conjugate conics `D² + ωS² + ω²m² = 0` over `Q(ω)` (no irreducibility certificate exists, correctly);
its rational points satisfy `m² = S² = D²` (zero cells), and the conic over `Q(ω)` is treated in §6. The
relation curves `121` (degree 8, plane genus 3), `112` (degree 9, genus 4), `122`, `212` (degree 16,
genus 9) and `123`, `132`, `213` (degree 25, genus 16): the maximal-order computation does not finish within
4–8 minutes per affine chart here, and remote runs (33–50 minutes per chart) were stopped unfinished
because they are not needed for the conclusions, by three exact bounds:

* every lift has genus `≥ g_B` (Riemann–Hurwitz), so the five curves of degree 16 and 25 have lifts of
  genus `≥ 9`;
* (odd degree) if `deg B` is odd and `|A| ≥ 4`, every cell line meets `B` with odd total multiplicity, so
  some place has odd contact with it; that place is a branch place (at most three cell lines are
  concurrent), hence `b ≥ 1`, `k ≥ 1` and the genus is `≥ 1 + 2(g_B − 1) + b/2`: for `112`, `≥ 8` on every
  cell set with at least four cells;
* (dropping cells) `k(A) ≥ k(9a) − (9 − |A|)`, because `V_A` has codimension `9 − |A|` in `V_{9a}` and the
  principal subgroup of `V_A` is its intersection with that of `V_{9a}`; for `121`, `k(9a) = 4` (relative
  degree 16 in the earlier attack's `root_genus.out`, refereed there), so `k ≥ 2` on seven cells and the
  genus is `≥ 1 + 4·2 = 9` (eight cells: `≥ 17`).

So none of the seven uncomputed relation curves gives a hit or a near miss (written proof, unrefereed, from
C1 and the published `k(9a)` of `121`).

## 4. The quartics with one non-square cell (the C9 lead)

For each quartic `Q` of the earlier attack's eight-line gluing with exactly one non-square restriction,
at cell `c0`, the lift to `X_{9 − c0}` can ramify only at places over singular points (all eight other
restrictions are squares up to scale, so the contact orders at smooth points are even). The table gives
the exact numbers (per curve in `summary.txt`):

| `g_B` | curves | singular points | `b` on `X_{9−c0}` | `k` | genus on `X_{9−c0}` | least genus, seven cells without `c0` |
|---:|---:|---|---:|---:|---:|---:|
| 0 | 2 | three nodes on crossings | 6 | 3 | **5** | 5 |
| 1 | 6 | two nodes on crossings | 4 | 3 or 4 | **9** (4 curves), 17 (2) | 9, 17 |
| 2 | 20 | one node on a crossing | 2 | 4 | 25 | 25 |
| 3 | 33 | none | 0 | 4 or 5 | 33 (15), 65 (18) | 33 (22), 65 (11) |

(The two general family members `p = 5` are counted in §6, not here.) The two rational quartics are
`omit0-quartic-7` (non-square cell `(−1, 1)`, nodes at the row point `(1:−1:0)`, the column point
`(1:0:1)` and the double crossing `(1:1:−1)`) and `omit4-quartic-9` = `4m⁴ − 8m²S² − 3m²D² + 4S⁴ + 12S²D²`
(centre, nodes at `(1:±1:0)` and `(0:0:1)`). The six genus-one quartics have their two nodes on triple
points, except `omit0-quartic-12` (one on the double crossing `(1:1:−1)`).

**Why the lead fails.** At each of these nodes both branches are transverse to every cell line through
the node (the computed contact orders are 1), and they have contact 0 with the other cell lines. A
branch is therefore a branch place of `X_A` as soon as `A` contains a cell through the node and a cell
not through it. A seven- or eight-cell set omits at most two cells, while a triple point carries three
cells and misses six; so every node on a triple point ramifies with both branches on every seven- and
eight-cell surface. A node on a double crossing (`omit0-quartic-7`, `omit0-quartic-12`) is unramified only
on the seven-cell set that omits exactly its two cells, and that set contains the non-square cell `c0`,
whose odd contacts at smooth points then ramify (on `XX./XXX/XX.` the double-crossing node of
`omit0-quartic-7` and of `omit0-quartic-12` is unramified, and the whole covers have `(b, k, g) = (8, 3, 9)`
and `(6, 3, 13)`). On the sets avoiding `c0` this forces `b = 6` for the rational quartics (genus
`1 − 2^k + 2^(k−2)·6 ≥ 5`) and `b = 4` for the genus-one quartics (genus `1 + 2^k ≥ 9`). *Computer algebra, exact; the explanation is a
written argument, unrefereed.*

## 5. All lifts of genus at most one on seven or eight cells

127 orbits of (curve, cell set) under the stabiliser of the curve, over the computed geometrically
integral plane curves over `Q` (not exhaustive over geometric components: the `p = 1` member of §6 splits
over `Q(ω)` into two conics whose lifts have genus 1 on `8c` and on seven-cell sets, with no
non-degenerate rational point since rational points force `m² = S² = D²`), listed in `summary.txt`
(section "lifts of genus <= 1"):

| Kind | seven cells | eight cells | nine | Field | Boards |
|---|---:|---:|---:|---|---|
| degenerate lines (`S = 0`, `S = ±D`, cell lines incl. `m = 0`) | 41 | 9 | 2 | mostly `Q` | degenerate (equal or zero entries) |
| non-degenerate lines through two crossings (5 line orbits) | 34 | 2 | 0 | `Q(sqrt −2)`, `Q(i)`, `Q(sqrt 2, sqrt 3)`, `Q(sqrt 2, sqrt 6)`, `Q(i, sqrt 3)`, … | none over smooth points |
| conics (17 orbits of `search/low-degree`, incl. `m² = S² + D²`) | 35 | 3 | 0 | `Q(sqrt 3)`, `Q(sqrt 2)`, `Q(i)`, `Q(sqrt 6)`, `Q(sqrt −2, sqrt −3)`, … | none (smooth curves) |
| bicuspidal quartic `(m² + 4mS − 3S² − D²)² = 8S²((m−S)² − D²)` on `7g` | 1 | 0 | 0 | `Q(sqrt 3, sqrt 6)` | none over smooth points |

For every non-degenerate hit some relation constant `κ_E` is not a rational square, so (Proposition C2(c)
of `search/low-degree`, refereed in `reviews/low-degree/REPORT.md`) the geometric components are conjugate
over that field and no rational point lies over a smooth point of the curve where all kept entries are
non-zero: the lines and conics are
smooth, and the two singular points of the bicuspidal quartic are cusps at crossings, where some `A`-cell
vanishes. So there is nothing to parametrise, no Weierstrass model over `Q` and no rank to compute:
**no hit yields a non-degenerate rational seven- or eight-square board.** (Rank computations over the
quadratic fields, for families of boards with entries in `Q(sqrt 3)` etc., are a different question;
see "Next".) The catalogued quartics, cubics and relation curves of the earlier attack contribute no hit
at all: their least seven-cell genus is 5 (§4), 57 (cubics), 7 (relation curves), 9 (`J0`, `J1`).

## 6. The two even families (omitted centre)

**The families.** With `M = m², T = S², Z = D²` (`families.py`, exact):

    F_p = p² Q2 + p Q1 + Q0,
    family a (template 113276): Q2 = −J0 = D⁴ − 2D²S² + 6D²m² + S⁴ + 6S²m² − 3m⁴,
        Q1 = 2(m² − D² − 3S²)(3m² + S² − D²),   Q0 = (m² + 3S² − D²)²,
    family b (template 119883): Q2 = 9D⁴ − 2D²S² − 10D²m² + 9S⁴ − 10S²m² + 5m⁴,
        Q1 = −2(3D⁴ + 2D²S² − 4D²m² + 3S⁴ − 4S²m² + m⁴),   Q0 = (m² − S² − D²)².

Both are conics in `(M:T:Z)` with coefficients quadratic in `p` (not linear pencils: two members pass
through a general point). **Discriminants:** `Q1² − 4 Q0 Q2 = 48 ∏ l_c` (family a) and `= −16 ∏ l_c`
(family b), the product over the eight non-centre cells. On a member, `(2p Q2 + Q1)² = Q1² − 4Q0Q2`.

**Special members.** Family a: `p = ∞` is `J0`; `p = 0` and `p = 2` are the double conics `m² + 3S² = D²`
and `m² − S² + 3D² = 0` (one board orbit); `p = −1` and `p = 3` are `3D²S² − 3D²m² − 4S⁴ − 7S²m² + 2m⁴`
and its image under `S ↔ D` (genus 2); `p = 1 ± 2/sqrt 3` (genus 2, over `Q(sqrt 3)`); `p = 1` is
`m⁴ + S⁴ + D⁴ − m²S² − m²D² − S²D²`, the product of the conjugate conics `D² + ωS² + ω²m²` over `Q(ω)`.
Family b: `p = 1/2` is `J1`; `p = 1/3` is `2m⁴ − m²(S² + D²) + S²D²` (genus 1); `p = 0`, `2/5` are the
double conics `m² = S² + D²`, `5m² = S² + D²`; `p = (1 ± 2i)/5` (genus 2, over `Q(i)`); `p = ∞` is
`9D⁴ − 2D²S² − 10D²m² + 9S⁴ − 10S²m² + 5m⁴` (smooth, genus 3); `p = 1` as above. The double conics at
`p = 0` of the two families, `m² = S² + D²` and `m² + 3S² = D²` (board-equivalent to `m² = S² − 3D²`),
are exactly the curves that carry the extra Picard classes of the centre-released eight-line double plane
found in `nine/picard/REPORT.md` (with the line `m = 0`): the families degenerate onto them.

**The fibration of `8c`.** On `8c` (`x_c² = l_c` for the eight non-centre cells) put
`p± = (−Q1 ± 4 sqrt 3 ∏ x_c) / (2 Q2)` (family a) resp. `(−Q1 ± 4i ∏ x_c)/(2 Q2)` (family b). These are
rational functions on `8c ⊗ Q(sqrt 3)` resp. `8c ⊗ Q(i)`, exchanged by any sign change of one `x_c`, and
the lift of `C_p` is `{p+ = p} ∪ {p− = p}`. So `p+ : 8c ⇢ P¹` is a fibration (after resolving its base
points) over `Q(sqrt 3)` resp. `Q(i)`, not over `Q`. Its fibres:

* **General fibre.** A general member is a smooth quartic of genus 3 on which the eight non-centre cell
  restrictions are squares: the eight cell lines are bitangents (or hyperflex lines). Its lift to `8c` is
  unramified (`b = 0`) with `k_div = 0` and `k = 5` (the half-bitangent classes span a rank-5 subgroup of
  `J[2]`): four components of genus `1 + 2⁵·2 = 65`, computed at `p = 5, 7, −3, 11, 1/7, −5/3, 13` for both
  families (`pencils.py`). Because the lift is a finite étale cover of a smooth proper family over the open
  set of smooth members, the number of components is the same for every smooth member. The principal
  relations are exactly `E_side` = the four cells `m ± S, m ± D`, `E_corner` = the four cells `m ± S ± D`,
  and all eight; their constants are exact identities in `p` (`M = m², T = S², Z = D²`):

      family a:  4p(p−2)(M−T)(M−Z) = −Q_p + ((p−1)M + (p−3)T + (p+1)Z)²,
                 3p(p−2)·∏corners  = −Q_p + (M + (3−2p)T + (2p−1)Z)²,
      family b:  4p(5p−2)(M−T)(M−Z) = −Q_p + ((5p−1)M + (1−3p)(T+Z))²,
                 p(5p−2)·∏corners   =  Q_p − (M + (2p−1)(T+Z))²,

  with `∏corners = (M + T − Z)² − 4MT`. So on `C_p`: `κ_side = p(p−2)`, `κ_corner = 3p(p−2)`, `κ_all = 3`
  (family a) and `κ_side = p(5p−2)`, `κ_corner = −p(5p−2)`, `κ_all = −1` (family b), modulo squares. Each
  fibre of `p+` is the union of two of the four components, distinguished by the sign of
  `∏_{E_side} x_c / h_side`: the fibration factors through the conic `B: w² = p(p−2)` (resp. `p(5p−2)`),
  which has the rational point `p = 0`, and `8c → B ≅ P¹` has connected fibres of genus 65.
* **Singular fibres** (lift to `8c`; genus, field): `J0` 9, `Q(sqrt 3)`; `J1` 9, `Q(i)`;
  `2m⁴ − m²(S²+D²) + S²D²` 9, `Q(i)`; the genus-2 members 25 (`p = −1, 3`, field `Q(sqrt 3)`) and 17
  (`p = 1 ± 2/sqrt 3`, `(1 ± 2i)/5`, over those fields); the double conics `m² + 3S² = D²` 17,
  `Q(sqrt −3, i)`, `5m² = S² + D²` 65, `Q(i)`, and **`m² = S² + D²` genus 1** (16 components over
  `Q(sqrt 2, i)`); each conic `D² + ωS² + ω²m² = 0` of `p = 1` (defined over `Q(ω)`) lifts to genus 1 on
  `8c` (`k = 3`, `b = 4`, 16 components over `Q(ζ12)`) and to genus 9 on the other eight-cell surfaces.
  None of these is defined over `Q`, and for the members with a rational parameter there are no
  rational points to look for (next item).

**Consequences** (written proof, unrefereed; Lean statements drafted in `CatalogueLifts.lean.draft`):
(a) If `p ∈ Q ∪ {∞}` and `(m:S:D) ∈ C_p(Q)` (family a), then `48 ∏ l_c = (2pQ2 + Q1)²`, so the eight
non-centre cells are not all non-zero squares (that would make `3` a square). This includes `J0`.
(b) For family b and real `p` (including `∞`), `−16 ∏ l_c = (2pQ2 + Q1)² ≥ 0` at every real point, so the
eight non-centre cells are never all positive (in particular never all non-zero squares). This includes
`J1` and `2m⁴ − m²(S²+D²) + S²D²`.
(c) Hence a rational point of `8c` with non-zero cells lies on members with `p ∈ Q(sqrt 3) \ Q`
(family a) resp. `p ∈ Q(i) \ Q` (family b), namely `p±` of the point, which are conjugate. Each fibre of
`p+` is a curve over `Q(sqrt 3)` (resp. `Q(i)`) that is not Galois-stable as a subvariety of `8c`, so it
meets its conjugate fibration's fibre in finitely many points: **no fibre of these fibrations contains
infinitely many rational points of `8c`.** For seven cells (centre and one more cell free) the
obstruction `κ_all` disappears, but the components have genus 65 and constant `κ_side` or `κ_corner`.

## 7. Near misses: genus 2 to 5 on seven cells

239 orbits of (curve, cell set) over the computed curves over `Q` (242 with the conjugate conics of the
split member of §6: one more of genus 3 and two of genus 5, over `Q(ζ₁₂)`): 46 of genus 3 (all on conics)
and 193 of genus 5 (107 on lines, 78 on
conics, 8 on the two rational C9 quartics); genus 2 and 4 do not occur. **None has components defined
over `Q`**, so none is a Chabauty problem over `Q`: by Proposition C2(c) they carry no rational point with
non-zero `A`-entries over smooth points of the curve (for the two quartics, at most finitely many over
their three nodes). By curve:

| Curve | Equation | Orbits (genus) | Fields |
|---|---|---|---|
| `xline(1,-2,-1)` | `m − 2S − D` | 21 (5) | `Q(sqrt 2)`, `Q(sqrt 2, sqrt 3)`, `Q(sqrt 2, sqrt 6)` |
| `xline(1,-3,-1)` | `m − 3S − D` | 21 (5) | `Q(sqrt 2)`, `Q(sqrt 2, sqrt 3)`, `Q(sqrt 2, sqrt 6)` |
| `xline(1,-3,-2)` | `m − 3S − 2D` | 10 (5) | `Q(sqrt 2, sqrt 6)` |
| `xline(2,-1,-1)` | `2m − S − D` | 11 (5) | `Q(i)`, `Q(i, sqrt 3)` |
| `xline(2,-1,0)` | `2m − S` | 12 (5) | `Q(i)`, `Q(i, sqrt 3)`, `Q(sqrt 3, sqrt −3)` |
| `xline(3,-1,-1)` | `3m − S − D` | 12 (5) | `Q(sqrt −2)` |
| `xline(3,-2,-1)` | `3m − 2S − D` | 10 (5) | `Q(sqrt −2)` |
| `xline(5,-3,-1)` | `5m − 3S − D` | 10 (5) | `Q(sqrt −6, i)` |
| `m² = S² + D²` | | 1 (3), 1 (5) | `Q(sqrt 2)` |
| `lowdeg-conic-0`: `3m² = 4(S² + SD + D²)` | | 6 (5) | `Q(sqrt 3)` |
| `lowdeg-conic-1`: `12m² + S² + 4D² − 12mS − 4SD` | | 20 (5) | `Q(sqrt −3, sqrt −2)`, `Q(sqrt −3, sqrt 6)` |
| `lowdeg-conic-2`: `8m² − 9S² − 16D² − 8mD` | | 6 (3), 5 (5) | `Q(sqrt 2)`, `Q(sqrt 2, sqrt 3)` |
| `lowdeg-conic-3`: `15m² − 25S² − 25D² + 6mS − 6mD − 14SD` | | 11 (5) | `Q(sqrt 6)` |
| `lowdeg-conic-4`: `32m² − 64S² − D² + 32mS − 32mD − 16SD` | | 6 (3), 3 (5) | `Q(sqrt 2)` |
| `lowdeg-conic-5`: `32m² − 64S² − 81D² + 32mS − 144SD` | | 6 (3), 3 (5) | `Q(sqrt 2)` |
| `lowdeg-conic-6`: `224m² − 256S² − 289D² + 32mS − 16mD + 256SD` | | 6 (3), 3 (5) | `Q(sqrt 2)` |
| `lowdeg-conic-7`: `160m² + 25D² − 96mS − 104mD + 24SD` | | 6 (3), 3 (5) | `Q(i)` |
| `lowdeg-conic-8`: `9m² − 8S² + 16D² + 8SD` | | 3 (3), 2 (5) | `Q(i, sqrt −2)`, `Q(sqrt 2, sqrt −2)` |
| `lowdeg-conic-9`: `7m² − 9S² − 9D² + 2mS + 2mD + 14SD` | | 2 (3), 4 (5) | `Q(sqrt 2)` |
| `lowdeg-conic-10`: `5m² + 4S² + 8mS + 4mD + 4SD` | | 4 (3), 5 (5) | `Q(i)` |
| `lowdeg-conic-11`: `2m² + S² − D² + 2mS` | | 2 (3), 4 (5) | `Q(i, sqrt 2)` |
| `lowdeg-conic-13`: `657m² + 49S² + 49D² − 450mS − 450mD + 226SD` | | 2 (3), 4 (5) | `Q(i, sqrt −2)`, `Q(sqrt 2, sqrt −2)` |
| `lowdeg-conic-14`: `5m² + 4mS + 4mD + 4SD` | | 2 (3), 4 (5) | `Q(i)` |
| `omit0-quartic-7` (§4) | see `curves_data.json` | 5 (5) | `Q(sqrt 3)` |
| `omit4-quartic-9`: `4m⁴ − 8m²S² − 3m²D² + 4S⁴ + 12S²D²` | | 3 (5) | `Q(i)`, `Q(i, sqrt 3)`, `Q(i, sqrt −3)` |

Cell sets and records: `summary.txt` (section "near misses") and `lifts.json`. Least genus of a lift
**over `Q`** on seven cells, non-degenerate curves: 7 (`012`, `021` on `7b`, `7d`; `102` on `7a`, `7g`), 17
(`lowdeg-conic-3`), 25 (several genus-two C9 quartics).

## 8. What is proved and what is computed

| Statement | Status |
|---|---|
| Genus rule C1 | written proof, independently refereed (earlier attack; `reviews/low-degree/REPORT.md`) |
| The routine computes `g_B`, `k`, `b`, genus, components and the field exactly as defined | computer algebra, exact; validated against all published values and the independent `search/low-degree` censuses (366 records, all agree) |
| Every number of `lifts.json` (hence §§3–5, 7) | computer algebra, exact, conditional on C1 |
| No hit of §5 carries a non-degenerate rational board over smooth points | computer algebra (the constants) + Proposition C2(c) (written proof, independently refereed) |
| §4 nodes on triple points ramify on every seven- and eight-cell surface; double-crossing nodes only escape on a set that keeps `c0` | computer algebra (contact orders), with a written explanation, unrefereed |
| Discriminant identities and the four side/corner identities of §6 | computer algebra, exact (polynomial identities, `check_identities.py`); Lean statements drafted (`ring`), not yet compiled |
| §6 consequences (a), (b) | written proof, unrefereed (elementary from the identities) |
| §6 fibration, genus 65, base conic, constancy of `k` over smooth members | computer algebra at 7 parameters per family + written argument (étale cover of a smooth proper family), unrefereed |
| §6 (c) "no fibre has infinitely many rational points" | written proof, unrefereed |
| `prior/heights/curves.json`, `omitted_cell` wrong for 38 of 76 entries | computer algebra, exact (restriction factorisations); `omitted_cell_check.json` |

Literature: the even families, their discriminant and the fibration of the centre-free eight-square
surface by their lifts are, as far as we searched (the earlier attack's `PART6`, `search/low-degree`,
`surfaces/invariants/PART2.md`, the bulletin's literature entries, Bremner I–II as summarised in
`literature/`), not stated elsewhere; Bremner's eight-square family over `Q(sqrt 3)` (`8c`, see
`surfaces/invariants/NAMES.md`) has the same field as family a, and the relation between the two is
worth checking (Next 3).

## 9. Reproduction

From the repository root. `sage-python` is Sage 10's Python; `.venv` is the repository's Python (SymPy).
Long Sage jobs were run under a shared limiter with `nice -n 19`; any Sage 10 installation works.

| Command | What | Time (loaded machine) |
|---|---|---|
| `sage-python -u search/catalogue-lifts/validate.py` | §2 | 33 s |
| `.venv/bin/python -B search/catalogue-lifts/families.py` | family members, `family_members.json` | seconds |
| `.venv/bin/python -B search/catalogue-lifts/track_curves.py` | `search/low-degree` curves, `track_curves.json` | seconds |
| `LIFTS_CACHE=<dir> LIFTS_TIME_CAP=240 LIFTS_CHARTS=0,2 sage-python -u search/catalogue-lifts/run_catalogue.py [ids]` | one JSON per curve; resumable; rerun until done | about 30 min for degree ≤ 4 |
| `LIFTS_CACHE=<dir> .venv/bin/python -B search/catalogue-lifts/merge.py` | `lifts.json`, `curves_data.json` | seconds |
| `.venv/bin/python -B search/catalogue-lifts/summarize.py > search/catalogue-lifts/summary.txt` | tables of §§3–7 (stabilisers by SymPy) | 1 min |
| `sage-python -u search/catalogue-lifts/pencils.py` | §6, `pencils.json` | 15 min |
| `.venv/bin/python -B search/catalogue-lifts/crosscheck_lowdeg.py` | §2 cross-check with `search/low-degree` | seconds |
| `.venv/bin/python -B search/catalogue-lifts/check_identities.py` | the identities of §6 and the `omitted_cell` check | seconds |

## Statements for Lean

Drafted in `CatalogueLifts.lean.draft` (not compiled here; for the Lean track):

1. `disc_a`, `disc_b`: `Q1² − 4Q0Q2 = 48·prod8`, `= −16·prod8` (`ring`).
2. The four side/corner identities of §6 (`ring`, with `p` a variable).
3. `J0_prod8`, `J0_not_eight_squares`: on `J0 = 0`, `48·prod8 = Q1²`, hence the eight non-centre cells
   are not non-zero integer squares (uses `3x² = y² → x = 0`, proof sketch via the 3-adic valuation).
4. `member_disc`, `famb_prod8_nonpos`: on a member of family b with parameter `a/b` (any `(a, b) ≠ 0`),
   `prod8 ≤ 0`.
5. Finite certificates per curve that are cheap to formalise: for each C9 quartic, the factorisation of
   the nine restrictions (eight squares up to scale) and the nodes with their tangent cones; for each
   non-degenerate hit, one relation `∏_{c∈E} l_c = κ h²` on the curve with `κ` non-square (polynomial
   identity modulo the curve's equation).

## Next

1. **Seven-square lifts of genus 7 over `Q`** of the relation curves `012`, `021` on Bremner's
   configuration `7b` and on `7d`, and of `102` on `7a` and `7g`: the only lifts defined over `Q` of genus
   below 17 in the catalogue (done in `PART2.md`: no non-degenerate rational point, 2-adic).
   Each is a `(Z/2)³`-cover of `P¹` branched at seven points (`prior/heights/seven_marks.py`, part 3: the
   points `0, ±1` and the four roots of the seventh-cell quartic), so its Jacobian is isogenous to the
   product of the Jacobians of the seven hyperelliptic quotients `y² = f_χ` (genera summing to 7).
   Concrete task: list the seven `f_χ`, compute ranks (`ellrank` for genus 1, 2-descent for genus 2), and
   run (elliptic) Chabauty on every quotient whose rank is below its genus; the rational points of the
   genus-7 curve map into those of each quotient.
2. **The genus-one lifts over quadratic fields** of §5 (e.g. Carlson's conic on `7b`, `m² = S² + D²` on
   `7h` over `Q(sqrt 2)`): ranks over those fields give infinite families of seven-square boards with
   entries in `Q(sqrt 2)`, `Q(sqrt 3)`; this is the bulletin's suggestion and costs a few `ellrank` calls
   per curve (tower over the field, `lowdeg.tower` adapted to a number field).
3. **The fibration of `8c` over `Q(sqrt 3)` by genus-65 curves (§6) versus Bremner's eight-square family
   over `Q(sqrt 3)`:** check whether Bremner's family lies on members of family a, i.e. whether its points
   have `p+ ∈ Q(sqrt 3)` constant or moving; if moving, the family is a multisection of this fibration.
4. **New curves, not the catalogue:** the catalogued curves are exhausted for seven and eight squares;
   the constructive search must come from new curves (the `search/branch-census` degree 3–5 patterns on
   seven cells, the sextic genus-one `B = 0` search of `search/low-degree`). Our routine accepts any plane
   curve over `Q` or a number field and can be pointed at their output immediately.
5. **Relation curves of degree 16 and 25** (not needed for the conclusions, lower bound genus ≥ 9): if
   wanted for completeness, compute them with Singular's normalisation on the remote slot (estimated well
   over 30 minutes each here).

[p5]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/PART5.md
