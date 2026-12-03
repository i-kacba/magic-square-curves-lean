# Seven-square marks, part 4: is a rational branch at `(1:0:0)` necessary? (wind-down round)

**Outcome.**

1. **Necessity fails for `(1:0:0)` itself.** No known infinite family passes through `(1:0:0)` along a
   rational branch. That covers the 19 six-square families tested and the 5 families on non-trivial
   Campedelli twists, where `(1:0:0)` cannot lie at all. *Computed, exact.*
2. **What replaces it.** Every one of the 24 families passes, along a rational branch, through some
   **degenerate** rational point of its lift. That is a point over the degenerate locus Δ (cell lines
   and the eight coincidence lines) whose fibre in the (twisted) cover is rational. In 22 of the 24, all
   kept cells there are non-zero and in the prescribed classes. The two `7h` genus-1 families instead
   reach a crossing point where two kept cells vanish. *Computed, exact.*
3. **Theorem 3′ (proved here, one line from Lemma F′).** Theorem 3 holds verbatim with `(1:0:0)`
   replaced by any rational point `Q` off the cell lines whose kept cell values `l_c(Q)` are all in one
   square class (on a twist: in the classes `λ·d_c`). `(1:0:0)` is the point of this set lying on all
   eight coincidence lines. The others on the trivial twist are degenerate boards with repeated
   entries, e.g. three squares in arithmetic progression on `S = 0`.
4. **Conjecture (weak evidence).** A curve over `Q` whose lift has a component of genus ≤ 1 over `Q`
   carrying infinitely many boards has a rational branch over a degenerate rational point of that lift.
   - Evidence: 24 of 24 known families.
   - Bias: the 16 six-square lines pass through such a point **by construction**. A line through a
     board and a triple point `q_L` keeps the cells of `L` constant, so where it meets `S = 0` or `D = 0`
     every cell takes one of `L`'s values.
   - The 5 twist families come from an independent box search.
   - A line meets Δ in at most 17 rational points, so for lines the condition is cheap. The conjecture
     is a search heuristic, not a theorem candidate.

Items 2 (the marks model at `(1:0:0)`) and 3 (the large-content sieve) of this round were skipped at
wind-down (see State for resumption). Labels as in `PART3.md`.

## 1. The experiment

**Families tested.**

- **Six-square lines** ([`six_square_lines.sage`](six_square_lines.sage), log
  [`out/six_square_lines.out`](out/six_square_lines.out)).
  - Construction: for each six-cell subset `A6` of the Bremner–Sallows seven, and each complete line
    `L` of `A6`, take the line through the board `P_B` and the triple point `q_L`.
  - The lift is `y_k² = c_k(t)` for the three cells off `L`. It has genus 1 and is isomorphic to its
    Jacobian `Y² = c₁c₂c₃`.
  - All 16 have rank 2 or 3 (PARI `ellrank`, lower = upper bound), and `P_B` has infinite order on each.
  - Ten sit on configurations with a complete row **and** a complete column (drop `(0,0)`, `(0,1)`,
    `(1,0)` or `(1,1)`), where Theorem L's analogue applies.
- **Profile curves** `012`, `021`, `102` of `prior/heights` §4.3(4)
  ([`profile_families.sage`](profile_families.sage), log
  [`out/profile_families.out`](out/profile_families.out)).
  - These are rational quartics. Each has exactly one six-cell set with a lift of genus ≤ 1: two full
    rows, with genus 0.
  - Each has a non-degenerate rational point at `x = −25/24`, so each is an infinite family.
- **Campedelli twist families** (`seven/campedelli/REPORT.md` §5, `reviews/campedelli/REPORT.md`).
  - Genus 0: the `7c` line `3m + S + D = 0`, and the two `7d` twists on `2m + S = 0`.
  - Genus 1, rank 1: the `7h` line `m − 2S + D = 0` and its mirror image `m + S − 2D = 0`.

**Test** ([`degenerate_points.sage`](degenerate_points.sage), log
[`out/degenerate_points.out`](out/degenerate_points.out)).

- Every rational parameter value over Δ is checked. For these rational base curves, the rational
  branches are exactly the parameters `t₀ ∈ P¹(Q)`.
- At such a `t₀`, write each cell as `l_c = (t − t₀)^{e_c} u_c + …`. The fibre of the cover
  `y_c² = d_c l_c` (up to a common factor) has a rational point iff the values `d_c u_c` lie in one square
  class within each parity of `e_c`.
- This is the residue field of the normalised fibre product after `t − t₀ = ε s²`.

| family | genus of lift | through `(1:0:0)` (rational branch) | degenerate rational point of the lift (rational branch) | kept cells non-zero and in prescribed classes there |
|---|---|---|---|---|
| six-square `012`, rows 0, 1 | 0 | no | yes: `(1:3:0)` on `D = 0` (rows `1, 4`) | **yes** |
| six-square `021`, rows 0, 1 | 0 | no | yes: `(4:−3:0)` on `D = 0` | **yes** |
| six-square `102`, rows −1, 1 | 0 | no | yes: `(5:3:0)` on `D = 0` (both rows class 2) | **yes** |
| 16 six-square lines `P_B q_L` (trivial twist) | 1, rank 2–3 | no (all 16) | yes (all 16): on `S = 0`, `D = 0` or `S = −D`, e.g. `(7225:0:5544)` = `85², 41², 113²` | **yes** (all 16); 2 also meet `q_L`, where the cells of `L` vanish |
| `7c` twist `(1,1,1,−2,1,−2,−2)`, `3m+S+D=0` | 0 | no (impossible on a non-trivial twist) | yes: `(2:−3:−3)` on `S = D` | **yes** |
| `7d` twist `(1,−3,3,1,−1,−3,3)`, `2m+S=0` | 0 | no (impossible) | yes: `(1:−2:2)` on `S = −D` | **yes** |
| `7d` twist `(1,1,3,−3,3,−3,−1)`, `2m+S=0` | 0 | no (impossible) | yes: `(1:−2:−2)` on `S = D` | **yes** |
| `7h` twist `(1,3,2,6,3,6,1)`, `m−2S+D=0` | 1, rank 1 | no (impossible) | yes: the crossing point `(1:1:1)` | **no**: cells `(−1,0)`, `(0,−1)` vanish |
| `7h` mirror `(1,6,2,3,6,3,2)`, `m+S−2D=0` | 1, rank 1 | no (impossible) | yes: `(1:1:1)` | **no** (same) |

The degenerate points found on the `7c` and `7d` twists match the degenerate hits of the box search
`seven/campedelli/search_N600.json`: `(2,−3,−3)`, `(1,−2,±2)`. This is an independent check of the
fibre test.

**Theorem 3′ (proved here).**

- *Statement.* Let `C` be a geometrically integral plane curve over `Q` whose normalisation has a rational
  place above a point `Q ∈ P²(Q)` off the cell lines of `A`. Suppose `l_c(Q) ∈ λ d_c Q*²` for every kept
  cell `c`, for some `λ` (`d = 1` on the trivial twist). Then `κ_n = d|_n` for every relation `n`. Every
  lift component of `C` on the twist `X_A^d` is defined over `Q` and has a rational point above `Q`.
- *Proof.* Lemma F′ (`PART3.md` §2.2) gives `κ_n ≡ ∏_n l_c(Q) ≡ λ^{|n|} d|_n = d|_n`, since `|n|` is
  even. Then argue as for Theorem 3(b): the cover is étale over `Q` and the fibre points
  `√(l_c(Q)/(λd_c))` are rational. ∎
- *Consequence.* The constructive target of `PART3.md` widens from `(1:0:0)` to the whole degenerate
  seed set. For the trivial twist that set is the rational points on the coincidence lines where the
  kept cells, which take fewer than nine distinct values there, are squares up to one common factor.
  Examples from the trivial-twist box search: `(25:0:24)` on `S = 0`, whose cells are the three squares
  in arithmetic progression `1, 25, 49`, and `(289:−120:−120)` on `S = D`.

## State for resumption

**Complete.**

- `PART3.md`: the referee's interim finding on Theorem 3 is applied. The hypothesis is now "a `Q`-rational
  place of the normalisation above `(1:0:0)`" in the outcome, the theorem, the list of proved
  directions, the target statement, the search instruction (`t₀ ∈ P¹(Q)`) and Next. The cubic
  `m D² = 8 S²(m+S)` is added as a Remark, with its node, its branches `t = ±√2` and the class 2 of the
  pair `m, m+S`.
- This part: the yes/no table, Theorem 3′, and the conjecture with its caveats.
- No job of this track is running.

**Not started (skipped at wind-down).**

1. *Item 2 of this round: the marks model at `(1:0:0)`.* What is known, unwritten and unrefereed:
   - All marks sit at `O` there, and the halves lie in `E[2]²`, which are the Kummer nodes `u, v ∈ {0, ±1, ∞}`.
   - The 2-adic ball corresponds to marks deep in the formal group.
   - A translate through both a 2-torsion pair and the known board's halves `(G1, G2)` would need
     `G1, G2` dependent over `End E`. No Q-rational translate does this, because `G1` and `G2` are
     independent on `E_154`. Graphs of isogenies or of multiplication are not checked.
2. *Task 4*, the large-content sieve of `REPORT.md` (D).

**Next, in order of value.**

1. Hand Theorem 3′ to `search/origin`. Seeding parametrised degree 4–6 curves at rational points of the
   coincidence lines, rather than only at `(1:0:0)`, is again one linear condition per seed. The
   seeds form 1-parameter families, e.g. the conic of three squares in arithmetic progression on `S = 0`,
   so the condition is cheaper than at `(1:0:0)`.
2. An unbiased necessity test. Build six-square genus-1 curves **not** through a collapse point, for
   example lines through two six-square boards. If one has positive rank and no rational branch over
   Δ, the conjecture fails for six squares and should be dropped.
3. The skipped items 1–2 above.

**Rerun** (each through the limiter, from `seven/marks/`; seconds to minutes):

~~~sh
sage six_square_lines.sage    > out/six_square_lines.out    # ranks of the 16 lines
sage degenerate_points.sage   > out/degenerate_points.out   # table rows: twists and lines
sage profile_families.sage    > out/profile_families.out    # table rows: profiles 012, 021, 102
~~~
