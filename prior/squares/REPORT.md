# Prior work: the earlier squares attack

**Credit.** Results of the owner's earlier squares attack (paused December 2026), previously unpublished;
work done by AI agents under the direction of [@i-kacba](https://github.com/i-kacba). That attack aimed at
*nine* squares (rarity, heights, arithmetic obstructions); this page imports only what bears on this
project: boards with seven or eight square cells, low-genus curves, geometry and quotients of the surfaces,
and exhausted searches. Everything here is unrefereed unless a label says otherwise.

**Labels used on this page** (one per item):

- **unrefereed; Lean (earlier)**: written proof, unrefereed; finite steps Lean-checked in the earlier project
  (Lean 4.33.1, Mathlib `0df444a3`), not yet ported to this repository.
- **unrefereed**: written proof, unrefereed.
- **computed**: computer algebra / numerics only (exact arithmetic). "Replayed" means the script is in
  [`scripts/`](scripts/) and was re-run from this repository with output identical to the earlier archive.
- **external report**: someone else's result or computation, as reported, not reproduced here.

Every imported note carries a header saying from which earlier note it comes; its text is otherwise
unchanged. Links inside those notes to material that was not imported have been replaced by plain text.

## 1. Coordinates

The earlier board `m+a, m−a−b, m+b / m−a+b, m, m+a−b / m−b, m+a+b, m−a` is **our layout with a = S,
b = D**: cell `(i, j)` has value `m + iS + jD`. Vocabulary of the earlier notes:

| Earlier term | In our terms |
|---|---|
| physical corners (cells `m±a`, `m±b`) | dual-grid points `(±1,0)`, `(0,±1)` (the *edge midpoints* of the 3×3 grid of points) |
| physical edges / side midpoints (cells `m±(a+b)`, `m±(a−b)`) | dual-grid points `(±1,±1)` (the *corners* of the grid of points) |
| opposite pair | cells `(i,j)` and `(−i,−j)` |
| offsets; the set `D(e)` | `\|S\|, \|D\|, \|S+D\|, \|S−D\|`; for a square centre `m = e²`, the set of `d > 0` with `e² ± d` both squares |
| rows / columns of the arithmetic rearrangement; "the eight progressions" | lines `i = const` / `j = const` of the grid of points; its eight collinear triples |
| centre-normalised chart `u = a/e²`, `v = b/e²`, forms `1±u, 1±v, 1±(u+v), 1±(u−v)` | `(m:S:D) = (1:u:v)` |
| slope chart `t = a/b`, `x = b/e²` | lines through `(1:0:0)` |
| two-axis chart `r = m/b`, `t = a/b`, cells `L_ij = r+it+j` | `(r:t:1) = (m:S:D)` |
| conic chart `[M:A:B]` | `(m:S:D)` |

**Bremner's board** is `(m:S:D) = (180625 : −41496 : 138600)` (coordinates coprime). Its two non-square cells
are `(i,j) = (−1,0)` (222121) and `(−1,1)` (360721), **adjacent on the non-central line `i = −1`**, whose third
cell `(−1,−1) = 289²` is a square. Normalised corner `D/m = 5544/7225`. Label: computed (re-checked here
by [`scripts/check_examples.py`](scripts/check_examples.py)).

## 2. Results

### 2a. Seven or eight square cells; constructions

| # | Statement in our coordinates | Label | Argument |
|---|---|---|---|
| A1 | Bremner's board as above: eight lines sum to 541875, entries distinct and positive, exactly seven squares, non-squares at `(−1,0)`, `(−1,1)`. | unrefereed; Lean (earlier) — the statement is a finite check, also re-checked here (computed) | [lines-through-bremner.md](lines-through-bremner.md) §1 |
| A2 | **Lines through Bremner's point.** On a line through `P₀ = (180625 : −41496 : 138600)` the six non-central square cells of the seed, `(1,0), (0,1), (0,−1), (1,1), (−1,−1), (1,−1)`, become `F_k(0)(1+c_k t)` with `F_k(0)` non-zero squares. If `r` of the `c_k` are distinct and non-zero, the cover of the line on which all six are squares has genus `1 + 2^(r−2)(r−3)`. Exactly 13 directions are exceptional: 4 with `r = 4` (in the affine chart `m = 180625`, direction `(dS, dD)` with slopes `dD/dS = 0, −1, 42025/41496, 138600/139129`; the last two pass through the triple points `(m:S:D) = (1:0:1)` and `(1:−1:0)`), and 9 with `r = 5`. All other directions have `r = 6`. **Hence every line through `P₀` keeping all seven squares has genus ≥ 5.** On this pencil at most six squares occur in genus 1 and five in genus 0. | **refereed** ([`reviews/prior-seven`](../../reviews/prior-seven/REPORT.md): confirmed);  Lean (earlier) — finite part also replayed (computed) | [lines-through-bremner.md](lines-through-bremner.md); [`scripts/bremner_pencil.py`](scripts/bremner_pencil.py) |
| A3 | From that pencil come 14 genus-one recipes keeping six squares (model `Y² = (X+k₂k₃c₁)(X+k₁k₃c₂)(X+k₁k₂c₃)` with the seed at `X = 0`). Four fix `D/m = 5544/7225`. On the other ten, the points `3P, 5P, …, 11P` give 46 positive distinct boards outside the seed orbit, each with exactly six squares. | **refereed** ([`reviews/prior-seven`](../../reviews/prior-seven/REPORT.md): confirmed: the multiple test on ten of the constructions reproduces the 46 six-square orbits); computed (replayed) | same |
| A4 | **Conics tangent to cell lines.** Of the 126 five-sets of cell lines, 98 contain three concurrent lines; the other 28 determine **18 smooth conics**, in 4 orbits of the dihedral group. Two are tangent to six cell lines: `3m² = 4(S² + SD + D²)` and `3m² = 4(S² − SD + D²)`, the two conics of Carlson's classification. The other 16 are tangent to five. All 18 equations are listed in [conic-lists.txt](conic-lists.txt). On each, two tangent cells have a non-square ratio of constants, so **none carries a board with nine square cells**. Through `P₀`: of 78 four-sets of cell lines in general position, 14 give a square discriminant `−16pqr(p+q+r)`, hence **28 conics tangent to four cell lines through Bremner's point**. On each, keeping all seven squares has genus 5. Genus-one covers keeping six squares gave 52 six-square boards. | **refereed** ([`reviews/prior-seven`](../../reviews/prior-seven/REPORT.md): confirmed);  Lean (earlier) — counts replayed (computed) | [tangent-conics.md](tangent-conics.md); [`scripts/tangent_conic.py`](scripts/tangent_conic.py) |
| A5 | **Value pencils.** These are the lines through `P₀` and a second board point: Turn `(180625 : −138600 : −41496)`, Flip `(180625 : −138600 : 41496)`, Mixed `(30525625 : −6720984 : 14565600)`. No parameter or common scale gives nine squares on any of the three. On **Mixed even eight squares are impossible**: modulo 29 at most seven cells have pairwise square products. | **refereed** ([`reviews/prior-seven`](../../reviews/prior-seven/REPORT.md): confirmed after completion: the proof for the Flip pencil must also treat the point (0:1:1) at infinity);  Lean (earlier) — local census replayed (computed) | [value-pencils.md](value-pencils.md); [`scripts/value_pencil.py`](scripts/value_pencil.py) (`local Mixed`, `local Turn`, `elliptic Flip`) |
| A6 | A board with eight square cells and a square centre has at least three complete opposite pairs. Any three of `S, D, S+D, \|S−D\|` satisfy a signed relation of type (1,1,1) or (2,1,1). Bremner's board has two complete pairs and two single square cells. | unrefereed | [searches.md](searches.md) |
| A7 | **Quartic-field control** `(m:S:D) = (425 : 104 : 304)`, board `529 17 729 / 625 425 225 / 121 833 321`. The eight lines sum to 1275. It has five squares over ℚ, eight over ℚ(√17) (all cells but 321) and nine over ℚ(√17, √321). | **refereed** ([`reviews/prior-seven`](../../reviews/prior-seven/REPORT.md): confirmed);  Lean (earlier) — re-checked here (computed) | [manuscript-quartic-field-control.tex](manuscript-quartic-field-control.tex); [`scripts/check_examples.py`](scripts/check_examples.py) |
| A8 | **Six-square catalogue**: 98 dihedral orbits of boards with exactly six square cells (46 from the pencil A3, 52 from the conics A4), plus Bremner. Lines and conics through two catalogue boards produced boards with at most five square cells (1,135 boards with four). | **refereed** ([`reviews/prior-seven`](../../reviews/prior-seven/REPORT.md): confirmed for lines: the 1,135 four-square orbits belong to the experiment on lines; no separate experiment on conics through two boards is documented in the import); computed (catalogue and census replayed) | [six-square-catalogue.md](six-square-catalogue.md), [six-square-catalogue.txt](six-square-catalogue.txt); [`scripts/six_square_catalogue.py`](scripts/six_square_catalogue.py), [`scripts/double_seed.py`](scripts/double_seed.py) |
| A9 | Nine squares on **seven lines** (not seven squares). For points `P_i` on `E_c: y² = x(x²−c²)` with `L, M, H` the abscissae of `2P₀, 2P₁, 2P₂`, the square `L, H+c, M−c / H−c, M, L+c / M+c, L−c, H` has six rows and columns and one diagonal equal. The other diagonal holds iff `L + H = 2M`. `E₂₁₀` has positive rank and gives infinitely many such squares. | **refereed** ([`reviews/prior-seven`](../../reviews/prior-seven/REPORT.md): confirmed after narrowing: seven sums are equal, and the eighth equals them if and only if L + H = 2M (the unconditional "never" of the earlier note is replaced by this equation));  Lean (earlier) | [axis-cosets.md](axis-cosets.md) §"Why the cube lift fails" (after Bremner, *On squares of squares* I); the `E₂₁₀` examples are in an earlier note that was not imported |

### 2b. Low-genus curves, parametrisations, elliptic curves

| # | Statement | Label | Argument |
|---|---|---|---|
| B1 | **Fixed-slope fibration.** On the line through `(1:0:0)` with `S/D = t` fixed, put `x = D/m`. The five cells `m ± D`, `m ± S`, `m + S + D` square give `C_t: y² = (1+x)(1−x)(1+tx)(1−tx)(1+(t+1)x)`, of genus 2 for admissible `t`. It always has the points `(0, ±1)`, which give repeated entries. Faltings gives finitely many boards per slope. The cross-ratio `((t−1)/(t+1))²` is strictly monotone, so infinitely many moduli occur. | unrefereed; Lean (earlier) | [global-height.md](global-height.md) |
| B2 | **Fixed progression.** On a line `i = const` (or `j = const`, or a diagonal) of the grid of points, fix the three cells of that triple as squares. The other six cells are linear in one parameter with distinct zeros. Their product gives a genus-2 double cover; adjoining all six roots gives a `(ℤ/2)⁶`-cover of `P¹` branched at 7 points, of **genus 49**. | unrefereed | [manuscript-fixed-progression.tex](manuscript-fixed-progression.tex) |
| B3 | **Single axis: `S ⊂ E³`.** Here `E: Y² = X³ − X`. The three cells of line `i` are `D·(r+it+j)`, `j ∈ {−1,0,1}`, with `r = m/D`, `t = S/D`; their product is `D³·X(X²−1)` with `X = r + it`, so a full line gives a point `P_i` of `E` over ℚ(√D) with abscissa `X_i = r + it`, and the three abscissae are in arithmetic progression. (The earlier note indexes the lines by 0, 1, 2.) `S = {X(P₀) + X(P₂) = 2X(P₁)}` is geometrically irreducible. **Its positive-dimensional cosets are exactly**: the three boundary curves; the CM cosets with `X₁ = 0` (centre 0); and the collision cosets `X₀ = X₁ = X₂`. Consequences: rank ≤ 1 of a full axis gives finiteness (Habegger; superseded by Heard's exclusion of rank one, external); one fixed square class of `S` or of `D` gives finitely many boards (Faltings). | **refereed** ([`reviews/prior-two-axis`](../../reviews/prior-two-axis/REPORT.md): irreducibility and the nine cosets confirmed; the specialisation of Caro–García-Fritz Theorem 1.2 gives the same list);  Lean (earlier) for the polar-balance lemmas  | [axis-cosets.md](axis-cosets.md) |
| B4 | **Two axes: `T ⊂ E⁶`.** Rows give `X(P_i) = r + it`, columns `X(Q_j) = (r+j)/t`, with radicands the row products `∏_j L_ij` and `t⁻³∏_i L_ij`, where `L_ij = r+it+j` are our cells at `(r:t:1) = (m:S:D)`. `T` is a geometrically irreducible degree-64 cover of the plane and **lies in no proper coset of `E⁶`**. It is NOT a quotient of the nine-square surface `V` (corrected by the referee): the column radicands have odd order along `S = 0`, so `T` and `V` are related through the common cover `V(√(S/m), √(D/m))`; transferring genus statements between them needs the actual pull-backs and branch data. | **refereed** (irreducibility and the coset statement confirmed; [`reviews/prior-two-axis`](../../reviews/prior-two-axis/REPORT.md)); Lean (earlier) | [axis-cosets.md](axis-cosets.md) §"Next direction" |
| B5 | Curves on `T` through a real admissible point (nine distinct cells of one sign). **Lines:** no constant elliptic relation when all six abscissae move; when one is constant, only relations in that coordinate. **Smooth conics:** relation rank ≤ 1 over ℤ[i], attained exactly on 18 conics `F_ik, G_jl, M_ij, J_ij` in a normalised chart (`r > 1+t`, `t > 0`), e.g. `J_ij: D(m + jD) = S(m + iS)`, on which the column abscissa `C_j` equals the row abscissa `R_i`; the full list is in [two-axis-conics.md](two-axis-conics.md) and, as equations in `(m:S:D)`, in [conic-lists.txt](conic-lists.txt). **Any base degree:** at most one independent relation supported on a pair of coordinates. A curve with a relation on ≤ 2 coordinates lies in no coset of codimension ≥ 2. | **refereed** ([`reviews/prior-two-axis`](../../reviews/prior-two-axis/REPORT.md): confirmed for curves through a real admissible point, in the normalised real chamber; the further relation on at least three coordinates in another block is required only IF a second independent relation exists; no classification is claimed in higher base degree when every non-zero relation has at least three coordinates); Lean (earlier) | [two-axis-lines.md](two-axis-lines.md), [two-axis-conics.md](two-axis-conics.md), [two-axis-pair.md](two-axis-pair.md), [two-axis-pair-residual.md](two-axis-pair-residual.md) |
| B6 | **Six-line K3 attached to a board.** Put `J = 3m⁴ − 6(S²+D²)m² − (S²−D²)²`. Over ℚ(√−J) six lines in the dual plane have complementary bracket products proportional to `3m` and the nine cells. The double plane branched there is a K3 surface. For a fixed finite set `T` of primes there are finitely many primitive nine-square boards such that every prime `p ≥ 5`, `p ∉ T`, dividing `J` has `v_p(J)` even and divides no cell root (Takamatsu, Sterk; no height bound). Also `−J` is a square modulo every cell. | unrefereed; Lean (earlier) for the congruences | [manuscript-six-line-k3.tex](manuscript-six-line-k3.tex) |
| B7 | Literature recorded by the earlier attack: Bruin–Thomas–Várilly-Alvarado Thm 1.5 (finitely many curves of genus 0 or 1 on V); Auel–Singer Prop. 3.1 (non-distinct locus: 128 conics, 32 genus-5 curves, 16 genus-49 curves) and Props 3.3–3.6 (16 elliptic components of the centre-zero section over ℚ(i)); the drew2apps report M3-12 (github.com/drew2apps/magic-square-of-squares-lean, `experiments/research-pairing/round16_moonshot`), which claims the genus-0 classification on the resolution (256 exceptional curves + 128 conics) and has an incomplete genus-1 list. | external report | [global-height.md](global-height.md) |

### 2c. Geometry of the nine-square surface V

| # | Statement | Label | Argument |
|---|---|---|---|
| C1 | V ⊂ P⁸ is a complete intersection of 6 quadrics, of degree 64, with 256 nodes. On the minimal resolution `K = 3H`, `K² = 576`, `q = 0`, and the resolution is simply connected. A smooth such intersection has Euler number 768; the orbifold `c₂ = 384`, Chern ratio 3/2. | external report (Auel–Singer) plus unrefereed arithmetic | [global-height.md](global-height.md), [self-maps.md](self-maps.md) |
| C2 | **Every dominant rational self-map of V is an automorphism** (canonical volume `576 ≥ 576d`). The automorphisms are the `2⁸` sign changes and the 8 symmetries of the board (Auel–Singer). They preserve the primitive centre root, so self-maps give no descent. | unrefereed | [self-maps.md](self-maps.md) |
| C3 | A general hyperplane section of V has gonality ≥ 32, so **V contains only finitely many integral curves of degree ≤ 31**. A real curve through a real point has even degree. **No real curve of degree 2 or 4 with genus-0 normalisation meets the distinct real locus at a smooth point.** The counting theorem `#{primitive nine-square boards, e ≤ E} ≪ E^{3/8}(log 2E)^{12}` uses these facts. | unrefereed | [manuscript-low-degree-curves.tex](manuscript-low-degree-curves.tex) |
| C4 | Fibrations recorded: lines through `(1:0:0)` (B1, genus 2 per fibre after five cells); the lines `i = const` (B2, genus 49); the two axis projections `V → T → E³`. | unrefereed | as cited |
| C5 | Asserted without proof in the earlier notes: `(m,S,D) ↦ (m+S, m−S, D)` turns the nine-line arrangement into `B₃`, and the labelled ball orbifold is commensurable with the Gaussian Picard modular group (Deligne–Mostow). | open (claim, unverified) | earlier note on axis curves, section on cuboid twists (not imported) **Refuted here:** the cell arrangement (8 triple, 12 double points) is not projectively B₃ (3 quadruple, 4 triple, 6 double points), and no uniform Kummer cover of it is a ball quotient ([`exotic/REPORT.md`](../../exotic/REPORT.md) §4, unrefereed). |

Not in the earlier work: invariants, singularities or quotients of the seven- and eight-square surfaces; a
count of the 16/8/3/1 cell configurations; any curve on a seven-square surface beyond A2–A4.

### 2d. Searches

See [searches.md](searches.md) for the exact ranges. In short: up to centre root 20,000, seven squares occur
only in Bremner's orbit and eight never (computed, earlier project). There is no 4-clique in the mean graph
of roots ≤ 5·10⁶ (computed, replayed). The external reports are Chaffin (no new seven-square board, centre
entry ≤ 10²⁸ / non-square centre ≤ 10¹⁴), Schwarz (excludes eight squares with square centre, `e ≤ 5·10⁸`),
MagicNumbers (nine squares, `e ≤ 10¹⁵`).

### 2e. Dead ends (each with its reason)

- **Lines through Bremner's point** keeping seven squares have genus ≥ 5. The six-square genus-one families gave nothing up to `11P` (A2, A3).
- **Smooth conics tangent to ≥ 5 cell lines** are excluded for nine squares by a square-class conflict between tangent constants. Four-tangent conics through Bremner's point have genus 5 for seven squares (A4).
- **Value pencils** between symmetric images of Bremner's board fail by local obstructions mod 23 and mod 29 or a constant non-square cell. Mixed fails even for eight (A5).
- **Doubled secants and tangents** on `E_c` give seven equal *lines* but never the eighth: 3 would have to be a square, or a mod-7 check fails (A9; earlier note on elliptic lifts, not imported).
- **Two-seed lines and conics, quadratic interpolation, coupled residual roots**: at most five or six squares; the seven-square hits have `S = D` (A8).
- **The fixed-slope route** needs finiteness of the slopes with full lifts, which is unproved; the genus-2 fibres vary in moduli (B1).
- **Descent by self-maps** is impossible, since all self-maps are automorphisms (C2).

## 3. Needs a referee

1. C3: in the step "two distinct integral curves in one linear system give a pencil of degree ≤ d on a hyperplane section", check that `H⁰(L − H) = 0` (`d < 64`) and the finiteness of numerical classes (from `C² ≥ −3d − 2`, Hodge index). No defect is visible; it is the step a referee should read.
2. C5 (`B₃` and Picard-modular commensurability) is a citation without computation.
3. All of 2b and 2c are written proofs that nobody has refereed. The two-axis classification (B4, B5) and the single-axis coset classification (B3) are the items this project is most likely to build on, so referee them first.
4. **Resolved here (computed):** the 18 conics of A4 and the 18 conics of B5 are **disjoint**, even after closing both lists under the symmetries of the nine-line arrangement (16 linear maps, i.e. the 8 projective symmetries with or without m ↦ −m) (the dihedral group on `(S,D)` and `m ↦ −m`). The A4 list is closed under that group. The B5 list generates 48 conics, each tangent to at most two cell lines, while every A4 conic is tangent to at least five. Exact computation: [`scripts/compare_conic_lists.py`](scripts/compare_conic_lists.py), output [conic-lists.txt](conic-lists.txt). By-product: the two six-tangent conics of A4 are exactly the conics `3m² = 4(S² ± SD + D²)` of Carlson's classification.

## 4. Not imported, and why

- The nine-square arithmetic: axis ranks and heights, prime support, Gaussian phases, fixed-fibre descents at specified corners and edges, counting bounds. These are irrelevant to constructions or curves on seven- and eight-square surfaces, and they make up most of the earlier archive.
- Brauer–Manin and descent notes. They are arithmetic obstruction theory, not curve geometry.
- The four-torsion field of the genus-2 curve with branch points `{−S, 0, S}` and `{m−D, m, m+D}` (whose nine differences are the cells). It is arithmetic. Statement: degree ≤ 16 on a nine-square board, 64 on Bremner's board (unrefereed).
- The Lean modules. They are staged outside the repository for this project's Lean track to port. Un-built Lean does not go into this repository.
- The earlier build and run logs. They contain machine-specific paths; every imported computation can be re-run instead.

## 5. Reproduction

From the repository root, with the project environment (`.venv`: Python with `sympy` and `cypari2`):

```
.venv/bin/python -B prior/squares/scripts/check_examples.py
.venv/bin/python -B prior/squares/scripts/bremner_pencil.py            # A2, A3 (< 1 s)
.venv/bin/python -B prior/squares/scripts/tangent_conic.py             # A4 (≈ 3 s)
.venv/bin/python -B prior/squares/scripts/value_pencil.py local Mixed  # A5 (also: local Turn, elliptic Flip)
.venv/bin/python -B prior/squares/scripts/double_seed.py               # A8 census (≈ 20 s; argument `lift` for the lifts)
.venv/bin/python -B prior/squares/scripts/six_square_catalogue.py      # A8 catalogue
.venv/bin/python -B prior/squares/scripts/compare_conic_lists.py       # §3 item 4
g++ -O2 -std=c++20 -o femg prior/squares/scripts/four_edge_mean_graph.cpp && ./femg 5000000
```

`center_first.py`, `quartic_lattice.py` and `quartic_orbit.py` are helper modules imported by the scripts
above. All arithmetic is exact (integers, `fractions`, `sympy` rationals; PARI only for group law and
point orders).
