# Second exotic track, part 3: the fibres of the quadric fibrations

Track `exotic2`, 2026-12-03, follow-up to [`PART2.md`](PART2.md). Scripts are in `exotic/second/scripts/`,
outputs in `exotic/second/data/`. Notation as in `PART2.md`. `P₀ = (1 : 0 : 0)` is the plane point of the
trivial square; the 64 points of `X_A` over it are rational. A curve whose lift has a **rational branch**
over `P₀` has all obstruction classes trivial (Theorem 3 of `seven/marks/PART3.md`).

## Outcome

1. **The special fibres of every quadric fibration on `7a`–`7h` are classified exactly** (§1).
   - Covered: the 371 genus-5 fibrations of Proposition F1 of `surfaces/picard`, i.e. the pencils of
     lines through a kept triple point (rank 3) and the two rulings of each tangential pencil of
     conics (rank 4). That makes 1,588 special members.
   - Result: 156 distinct plane curves carry fibre components of geometric genus ≤ 1, each with its
     component field, components per fibre, local filter and `P₀` column (tables in §1.3).
   - **Every component is defined over `K_A`.**
   - No non-degenerate component is defined over `Q`, and none passes the local filter of Theorem L.
   - **No non-degenerate component lies over `P₀` at all.** The components over `P₀` are the lifts of
     the degenerate lines `S = 0`, `D = 0` and `S = ±D`, which are defined over `Q`.
   - Cross-check: the conics over `Q` coincide with the genus-≤1 conics of the independent census
     `search/low-degree/census.json` (45 of 45, no extra and none missing, under board symmetries). The
     line genera agree with `surfaces/invariants/lines.json`.
   - Status: computer algebra, exact. The completeness of the list of special members is a written
     argument (§1.1), unrefereed.
2. **`NS` of the eight- and nine-square resolutions is split by `Q(ζ₂₄)`** (§3).
   - The spanning set reproduces the refereed Picard numbers: 164, 157, 150 for `8a`, `8b`, `8c` and
     426 for `9a`.
   - The characters generate the square classes of `⟨−1, 2, 3⟩`. Theorem F therefore holds for eight
     and nine squares without the projection hypothesis.
   - Status: computer algebra, exact, on refereed inputs; unrefereed.
3. **Free-cell descent** (§4). A curve of genus ≤ 1 with `Y² ≥ 0` over a smooth plane curve is a
   double cover of a curve of genus ≤ 1 on a six-square K3 surface, with at most 4 branch points.
   - This is a direct corollary of Proposition Δ (c), which is refereed. Status: written proof,
     unrefereed.
   - Tested on the 91 census lifts.
   - It is the starting point of the proposal in *State for resumption*.
4. **The referee's corrections to `PART2.md`, and the last one to `REPORT.md`, are applied** (§5).
5. Dropped at the wind-down: the lattice enumeration of fibration classes (§2, script prepared, not
   run to completion), and items 3 and 4 of the round. No candidate board.

## 1. Fibres of the quadric fibrations (`fibres.sage`, `fibres_check.py`, `fibres_table.py`)

### 1.1 What is enumerated, and why the list is complete

By Proposition F1 of `surfaces/picard` the quadrics of rank 3 and 4 through `X_A` give genus-5
fibrations of `X̃_A`.

**Rank 3.** Take a kept triple point `p`, the common point of a full grid line. The fibres lie over the
lines through `p`.
- A general line through `p` meets the four other cell lines in four points, and it meets the
  exceptional curve over `p`, which is odd.
- So `B = 5` and `r = 4`, which gives genus 5.
- Genus ≤ 1 needs `B ≤ 4`. This holds for every `r`: `r = 1` gives `g = B/2 − 1`, and `r = 0` gives
  `B = 0`.
- A line cannot be tangent to a line. So `B` drops only when the line passes through a second
  crossing point (by 1, or by 2 at a triple point), or when it is a cell line.

**Rank 4.** Take a four-set `T ⊂ A` with no collinear triple, and let `E = A ∖ T` be the other three
cells.
- The fibres of the two rulings of `Σ_{c∈T} λ_c x_c² = 0` lie over the conics tangent to the four lines
  of `T`. These conics form a pencil in the dual plane, and the rulings are defined over `Q(√c_T)`.
- A smooth member has six odd places, its intersections with the `E`-lines. So `B = 6` and `r = 3`,
  which gives genus 5.
- `B ≤ 4` needs a total reduction of at least 2. The possible reductions are these:
  - a tangency to an `E`-line removes 2 odd places;
  - passage through a crossing of two `E`-lines removes 1, or 2 at a triple point.
- A tangency point of a `T`-line that lies on an `E`-line keeps one odd place there, so it removes
  nothing.
- So every member with `B ≤ 4` is tangent to an `E`-line, passes through a crossing of two `E`-lines,
  or is degenerate, i.e. a double diagonal line of `T`.
- `fibres.sage` takes every member of these three kinds and computes `B` exactly.

So every fibre component of geometric genus ≤ 1 that maps onto a plane curve lies over one of these
special members. The other components are contracted to points of the plane: these are node and
exceptional curves.

For each special member, `fibres.sage` computes exactly, over the member's field (`Q` or a quadratic
field):
- the odd places, `r` and `B`;
- the genus `1 + 2^{r−2}(B − 4)` of the components;
- the relation constants `κ` (Proposition C2), which give the field of the components;
- for curves over `Q`, the local filter of Theorem L (`seven/marks/PART2.md`, refereed): `24 | F(1,0,0)`
  and solubility of `F(1, 8s, 8d) = 0` in `Z₂` and of `F(1, 3s, 3d) = 0` in `Z₃`.

The number of lift components in one fibre is `2^{r_gen − r}`, with `r_gen = 4` (rank 3) or `3`
(rank 4). A value `> 1` means a reducible fibre, whose components all have the listed genus. A rank-4
fibre over a double diagonal line is non-reduced; the table marks it "double line".

### 1.2 Summary

| surface | fibrations | special members | genus-≤1 records | distinct curves | non-degenerate | reducible fibres | outside `K_A` | over `P₀` (all degenerate) | census conics matched |
|---|---|---|---|---|---|---|---|---|---|
| `7a` | 35 | 136 | 63 | 17 | 8 | 13 | 0 | 2 | 4 / 4 |
| `7b` | 42 | 180 | 76 | 19 | 11 | 15 | 0 | 3 | 3 / 3 |
| `7c` | 42 | 178 | 79 | 17 | 10 | 16 | 0 | 3 | 3 / 3 |
| `7d` | 49 | 218 | 80 | 16 | 10 | 14 | 0 | 4 | 5 / 5 |
| `7e` | 49 | 224 | 99 | 25 | 18 | 19 | 0 | 3 | 8 / 8 |
| `7f` | 49 | 198 | 75 | 17 | 13 | 11 | 0 | 3 | 7 / 7 |
| `7g` | 49 | 212 | 87 | 22 | 17 | 15 | 0 | 2 | 5 / 5 |
| `7h` | 56 | 242 | 95 | 23 | 18 | 14 | 0 | 3 | 10 / 10 |

*Reducible fibres* counts distinct curves whose components come several to a fibre.

The column "census conics matched" compares the conics over `Q` found here with the genus-≤1 conics of
`search/low-degree/census.json` that are tangent to at least four lines of `A`, mapped by board
symmetries (`fibres_check.py`). No conic is missing on either side. The quadratic-field conics (0, 1,
1, 0, 1, 0, 4, 0 per surface) are new. All of them are defined over `K_A`, and none passes through `P₀`.

**The `P₀` column.**
- A component `Y` has a rational place over `P₀` only if two things hold: its plane curve has a rational
  branch at `P₀`, and `Y` itself is defined over `Q`. A rational place is fixed by Galois, and a branch
  determines its curve.
- For a line or a smooth conic over `Q` through `P₀`, the first condition is automatic. The second holds
  exactly when every `κ` is a square (Proposition C2), and then all `2^{6−r}` components qualify.
- None of the non-degenerate genus-≤1 curves passes through `P₀`, over `Q` or over a quadratic field.
- So **no genus-≤1 fibre component of a quadric fibration has a rational place over `P₀`, apart from the
  lifts of `S = 0`, `D = 0` and `S = ±D`.** Those lines consist of degenerate squares (two equal
  entries).

### 1.3 The fibre components of genus ≤ 1, surface by surface

Columns:
- *plane curve*: the image in `P²` in the coordinates `(m, S, D)`. For a curve over `Q(√a)`, the table
  shows only the field, and the full matrix is in `data/fibres_table.json`.
- *(deg.)*: a cell line, or a coincidence line `aS + bD = 0`. Its points are degenerate squares.
- *g*, *r*, *B*: genus of each lift component, rank of the odd-place masks, and number of odd places.
- *per fibre*: components of the lift in one fibre of the fibration (`1` means an irreducible fibre).
  "double line" means the curve occurs only as the support of a double fibre of a rank-4 fibration.
- *component field*: the plane field with `√κ` adjoined. For quadratic-field conics it lies in `K_A`,
  verified with the `κ` in `data/fibres_table.json`.
- *24 \| F(1,0,0) · Z₂ · Z₃*: the three local conditions of Theorem L (✓ = satisfied). "—" means the
  curve is not over `Q`.
- *rational place over P₀*: as in §1.2.

#### `7a`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `8*D**2 + 8*D*S - 16*S**2 - 9*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `8*D**2 - 8*D*S - 16*S**2 - 9*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `D**2 - S**2 + 2*S*m - 2*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `D**2 - S**2 - 2*S*m - 2*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `-D + S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `-D - S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `D + S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `D - S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `m = 0` (deg.) | 0 | 2 | 3 | 4 | Q(i) | ✗ · ✗ · ✗ | no |
| `-D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `-D + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `-D - S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `D + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `D - S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |

#### `7b`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `-4*D**2 + 4*D*S - 4*S**2 + 3*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-4*D**2 + 4*D*S - S**2 - 12*S*m - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| `-64*D**2 - 16*D*S - 32*D*m - S**2 + 32*S*m + 32*m**2 = 0` | 1 | 3 | 4 | 1 | Q(√2) | ✗ · ✗ · ✗ | no |
| conic over Q(√-2) | 1 | 3 | 4 | 1 | Q(√-2)(√κ) ⊂ K_A | — | no |
| `-3*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D + S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `-D + S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `D + 2*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D + S + 3*m = 0` | 1 | 3 | 4 | double line | Q(√-2) | ✗ · ✗ · ✓ | no |
| `S + 2*m = 0` | 1 | 3 | 4 | double line | Q(i) | ✗ · ✗ · ✗ | no |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S = 0` (deg.) | 1 | 3 | 4 | 2 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `D + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `D - S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i) | ✗ · ✗ · ✗ | no |

#### `7c`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `-25*D**2 + 14*D*S - 6*D*m - 25*S**2 - 6*S*m + 15*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√6) | ✗ · ✗ · ✗ | no |
| `-4*D**2 - 4*D*S - S**2 - 12*S*m - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| `-D**2 - 4*D*S - 12*D*m - 4*S**2 - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| conic over Q(√-3) | 1 | 3 | 4 | 1 | Q(√-3)(√κ) ⊂ K_A | — | no |
| `D + S + 3*m = 0` | 0 | 2 | 3 | 4 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `-D + S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `3*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + 3*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D - S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `D + S + m = 0` (deg.) | 0 | 2 | 3 | 4 | Q(√2) | ✗ · ✗ · ✗ | no |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S = 0` (deg.) | 1 | 3 | 4 | 2 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `D - S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i) | ✗ · ✗ · ✗ | no |

#### `7d`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `-4*D**2 + 4*D*S - 4*S**2 + 3*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-4*D**2 - 4*D*S - 4*S**2 + 3*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-9*D**2 - 16*S**2 + 8*S*m + 8*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D**2 + 4*D*S - 12*D*m - 4*S**2 - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| `-D**2 - 4*D*S + 12*D*m - 4*S**2 - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| `S + 2*m = 0` | 0 | 2 | 3 | 4 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `-2*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `2*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S = 0` (deg.) | 1 | 3 | 4 | double line | Q | ✓ · ✓ · ✓ | yes |
| `D + S = 0` (deg.) | 1 | 3 | 4 | double line | Q | ✓ · ✓ · ✓ | yes |
| `S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i) | ✗ · ✗ · ✗ | no |

#### `7e`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `-16*D**2 + 8*D*m - 9*S**2 + 8*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-25*D**2 + 14*D*S + 6*D*m - 25*S**2 + 6*S*m + 15*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√6) | ✗ · ✗ · ✗ | no |
| `-4*D**2 + 4*D*S - 4*S**2 + 3*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-4*D**2 + 4*D*S - S**2 - 12*S*m - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| `-4*D**2 - 4*D*S - S**2 + 12*S*m - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| `-81*D**2 + 144*D*S - 64*S**2 - 32*S*m + 32*m**2 = 0` | 1 | 3 | 4 | 1 | Q(√2) | ✗ · ✗ · ✗ | no |
| `-D**2 - 4*D*S + 12*D*m - 4*S**2 - 12*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√-2, √-3) | ✗ · ✗ · ✗ | no |
| `24*D*S + 96*D*m - 25*S**2 - 104*S*m - 160*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i) | ✗ · ✗ · ✗ | no |
| conic over Q(√6) | 1 | 3 | 4 | 1 | Q(√6)(√κ) ⊂ K_A | — | no |
| `-2*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-3*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D + S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `-D + S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `-D - S + 3*m = 0` | 1 | 3 | 4 | double line | Q(√-2) | ✗ · ✗ · ✓ | no |
| `-S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D + 2*m = 0` | 1 | 3 | 4 | double line | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D - S + 3*m = 0` | 1 | 3 | 4 | 2 | Q(√-2) | ✗ · ✗ · ✓ | no |
| `S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S = 0` (deg.) | 1 | 3 | 4 | 2 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `-D - S + m = 0` (deg.) | 1 | 3 | 4 | double line | Q(√2) | ✗ · ✗ · ✗ | no |
| `S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(i) | ✗ · ✗ · ✗ | no |

#### `7f`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `-4*D**2 + 4*D*S - 4*S**2 + 3*m**2 = 0` | 0 | 1 | 2 | 4 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-4*D**2 + 4*D*S + 8*D*m - 4*S*m - 5*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i) | ✗ · ✗ · ✗ | no |
| `-4*D**2 + 4*D*S - 8*D*m + 4*S*m - 5*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i) | ✗ · ✗ · ✗ | no |
| `-4*D*S + 4*D*m + 4*S*m - 5*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i) | ✗ · ✗ · ✗ | no |
| `-4*D*S - 4*D*m - 4*S*m - 5*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i) | ✗ · ✗ · ✗ | no |
| `4*D*S + 4*D*m - 4*S**2 - 8*S*m - 5*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i) | ✗ · ✗ · ✗ | no |
| `4*D*S - 4*D*m - 4*S**2 + 8*S*m - 5*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i) | ✗ · ✗ · ✗ | no |
| `-D + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `-D + S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `-S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D - S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `S + 2*m = 0` | 1 | 3 | 4 | 2 | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `-D + S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `m = 0` (deg.) | 0 | 2 | 3 | 4 | Q(i) | ✗ · ✗ · ✗ | no |

#### `7g`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `-9*D**2 - 16*S**2 - 8*S*m + 8*m**2 = 0` | 0 | 2 | 3 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-25*D**2 + 14*D*S - 6*D*m - 25*S**2 - 6*S*m + 15*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√6) | ✗ · ✗ · ✗ | no |
| `-25*D**2 - 14*D*S + 6*D*m - 25*S**2 - 6*S*m + 15*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√6) | ✗ · ✗ · ✗ | no |
| `-4*D**2 + 4*D*S - 4*S**2 + 3*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-4*D**2 - 4*D*S - 4*S**2 + 3*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√3) | ✗ · ✗ · ✗ | no |
| conic over Q(√-2) | 1 | 3 | 4 | 1 | Q(√-2)(√κ) ⊂ K_A | — | no |
| conic over Q(√-2) | 1 | 3 | 4 | 1 | Q(√-2)(√κ) ⊂ K_A | — | no |
| conic over Q(√-3) | 1 | 3 | 4 | 1 | Q(√-3)(√κ) ⊂ K_A | — | no |
| conic over Q(√3) | 1 | 3 | 4 | 1 | Q(√3)(√κ) ⊂ K_A | — | no |
| `-3*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D + 2*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D + 3*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D + S + 3*m = 0` | 1 | 3 | 4 | double line | Q(√-2) | ✗ · ✗ · ✓ | no |
| `3*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + 2*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + 3*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + S + 3*m = 0` | 1 | 3 | 4 | double line | Q(√-2) | ✗ · ✗ · ✓ | no |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `m = 0` (deg.) | 1 | 3 | 4 | double line | Q(i) | ✗ · ✗ · ✗ | no |

#### `7h`

| plane curve | g | r | B | per fibre | component field | 24 \| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |
|---|---|---|---|---|---|---|---|
| `-4*D**2 + 4*D*S - 4*S**2 + 3*m**2 = 0` | 0 | 1 | 2 | 4 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-16*D**2 + 8*D*m - 9*S**2 + 8*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-25*D**2 + 14*D*S + 6*D*m - 25*S**2 + 6*S*m + 15*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√6) | ✗ · ✗ · ✗ | no |
| `-256*D**2 + 256*D*S - 32*D*m - 289*S**2 + 16*S*m + 224*m**2 = 0` | 1 | 3 | 4 | 1 | Q(√2) | ✗ · ✗ · ✗ | no |
| `-289*D**2 + 256*D*S + 16*D*m - 256*S**2 - 32*S*m + 224*m**2 = 0` | 1 | 3 | 4 | 1 | Q(√2) | ✗ · ✗ · ✗ | no |
| `-4*D**2 - 4*D*S - 4*S**2 + 3*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√3) | ✗ · ✗ · ✗ | no |
| `-49*D**2 - 226*D*S - 450*D*m - 49*S**2 - 450*S*m - 657*m**2 = 0` | 1 | 3 | 4 | 1 | Q(i, √2) | ✗ · ✗ · ✗ | no |
| `-9*D**2 + 14*D*S - 2*D*m - 9*S**2 - 2*S*m + 7*m**2 = 0` | 1 | 3 | 4 | 1 | Q(√2) | ✗ · ✗ · ✗ | no |
| `-9*D**2 - 16*S**2 + 8*S*m + 8*m**2 = 0` | 1 | 2 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-D**2 - S**2 + m**2 = 0` | 1 | 3 | 4 | 1 | Q(√2) | ✗ · ✗ · ✗ | no |
| `-2*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `-3*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `2*D + S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + 2*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D + 2*m = 0` | 1 | 3 | 4 | double line | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D - 2*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `D - 3*S + m = 0` | 1 | 3 | 4 | 2 | Q(√2, √3) | ✗ · ✗ · ✗ | no |
| `S + 2*m = 0` | 1 | 3 | 4 | double line | Q(i, √3) | ✗ · ✗ · ✗ | no |
| `D = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `S = 0` (deg.) | 0 | 2 | 3 | 4 | Q | ✓ · ✓ · ✓ | yes |
| `-D + S = 0` (deg.) | 1 | 3 | 4 | double line | Q | ✓ · ✓ · ✓ | yes |
| `D + S + m = 0` (deg.) | 1 | 3 | 4 | 2 | Q(√2) | ✗ · ✗ · ✗ | no |
| `m = 0` (deg.) | 1 | 3 | 4 | double line | Q(i) | ✗ · ✗ · ✗ | no |

**Remarks.**
- The `7h` conic `−49D² − 226DS − 450Dm − 49S² − 450Sm − 657m² = 0` is the census conic
  `λ = 32/41` of `PART2.md` §1.3. It is written here in the cell set of
  `surfaces/invariants/configurations.json`, which the board symmetry `(S, D) → (−S, −D)` maps to the
  census cell set. Here it is an irreducible
  fibre (`per fibre = 1`), as the referee found.
- The `7h` conic `−4D² + 4DS − 4S² + 3m² = 0` (genus 0, `r = 1`, four components per fibre over
  `Q(√3)`) is Carlson's conic at `λ = 2`. Its components are components of reducible fibres.
- Fields that occur: `Q`, `Q(i)`, `Q(√±2)`, `Q(√3)`, `Q(√6)`, `Q(i, √2)`, `Q(i, √3)`, `Q(√2, √3)` and
  `Q(√−2, √−3)`, plus the quadratic-field conics. All of them lie in `Q(ζ₂₄)`. The degenerate lines over
  `P₀` are the only curves with component field `Q`.

## 2. Fibration classes in the curve lattice (dropped)

`fibration_classes.py` enumerates the isotropic classes `F` with `K·F = e ≤ EMAX` in the explicit curve
lattices of `surfaces/picard` (`xa_*`). It uses PARI's `forqfvec` on the positive definite form
`(K·v)² − 8v²` and keeps the classes that are non-negative on all generators.
- It was started on `7b` with `EMAX = 8`, ran for more than ten minutes without finishing, and was
  stopped at the wind-down. **There is no result.**
- The script is kept as the template for the K3 version proposed in *State for resumption*, where the
  lattice rank is at most 20 and nefness has a complete test.

## 3. The field of `NS` for eight and nine squares (`ns_field_89.py`)

The method is that of `ns_field.py` (`REPORT.md` §2), extended to sets of 8 and 9 cells. `NS ⊗ Q` is
the sum, over even subsets `T`, of the following pieces:
- `T = ∅`: `H` and the node sums, over `Q`;
- node pieces, with character `Q(√Π_{d∈T} l_d(p))`;
- del Pezzo pieces (`|T| = 4`), with character `c_T`;
- K3 pieces (`|T| = 6`), whose characters are re-derived from the split curves of `surfaces/picard`;
- eight-line pieces (`|T| = 8`).
  - By `surfaces/picard/NINE.md` these carry algebraic classes only for type `8c`: the split classes of
    `m = 0`, of `m² = S² + D²` and of `m² = S² − 3D²`.
  - Their characters, re-derived by factoring `f_T` on each curve, are `1`, `−1` and `3`.

| surface | rank of spanning set | refereed `ρ` | characters | `[K : Q]` | rank over `Q` |
|---|---|---|---|---|---|
| `8a` | 164 | 164 | `⟨−1, 2, 3⟩` | 8 | 86 |
| `8b` | 157 | 157 | `⟨−1, 2, 3⟩` | 8 | 86 |
| `8c` | 150 | 150 | `⟨−1, 2, 3⟩` | 8 | 82 |
| `9a` | 426 | 426 | `⟨−1, 2, 3⟩` | 8 | 222 |

- The ranks match, so the pieces span `NS ⊗ Q`. The splitting field is `Q(i, √2, √3) = Q(ζ₂₄)` in all
  four cases.
- This is consistent with Theorem F″ (unramified outside {2, 3}). It also answers the question left
  open in `PART2.md` §1.4: the full nine-square `NS` is split by `Q(ζ₂₄)`.

*Status: computer algebra, exact, on the refereed Picard numbers; unrefereed.*

## 4. Free cells and descent to six-square K3 surfaces (`free_cells.py`)

**Corollary D (free-cell descent).** Let `Y` be a lift component of geometric genus `g ≤ 1` over a smooth
plane curve `C` on `X̃_A`, with `Y² ≥ 0`. Then three things hold:
- `A` has a free cell `c` for `C`;
- `Y = π_c⁻¹(Y′)`, where `π_c : X_A → X_{A∖c}` is the quotient by the sign `e_c`, and `Y′` is a curve on
  the six-square K3 surface `X_{A∖c}`;
- `Y → Y′` has degree 2, and with `b` its number of branch points,

  `2g − 2 = 2(2g′ − 2) + b`, so `(g, g′, b) ∈ {(0, 0, 2), (1, 0, 4), (1, 1, 0)}`.

Moreover `K·Y = D_c·Y′` and `Y² = 2Y′²`, on the singular models.
- `π_c` is branched along `D_c = π⁻¹(line c) ∈ |2h|`, where `h` is the hyperplane class of
  `X_{A∖c} ⊂ P⁵`.
- `K = π_c*h`, so the projection formula gives both identities.

*Proof.*
- Proposition Δ (c) gives `f ≥ 1`.
- A free cell has `e_c` in the stabiliser of `Y` (Proposition Δ (a)). So `Y` is `e_c`-stable and is the
  full preimage of its image.
- `e_c` acts non-trivially on `Y`, because `C` is not the line `c`.
- Riemann–Hurwitz and the projection formula give the rest. ∎

*Status: written proof, unrefereed. Inputs: Proposition Δ, refereed.*

**Test on the census** (`free_cells.py`, exact, 91 lifts of lines and smooth conics over `Q`):
- 76 of the 91 lifts have a free cell.
- The lift with `Y² ≥ 0` (the `7h` conic) has one, as the corollary requires.
- The triples `(g, g′, b)` over all free cells are `(0, 0, 2)` × 8, `(1, 0, 4)` × 132 and `(1, 1, 0)` × 6.
- For every free cell, `r(A ∖ c) = r(A) − 1` as predicted.

## 5. Corrections applied (referee of `PART2.md`)

1. **Proposition Δ** (outcome item 5 and §1.2b).
   - Singular points of `Y` lie *only over* contacts with free cells. The converse is false.
   - The counterexample is the referee's `7h` member `λ = 1/2` at the crossing `(1 : 1 : −1)`: a free
     cell meets it transversally, the tangent cell is not free, and both local branches are smooth.
   - Now stated with the local tests of the referee's table.
2. **The `7h` fibres** (outcome item 6 and §1.3).
   - `λ = 32/41` is an irreducible fibre with four nodes. Every smooth full fibre has genus 5.
   - Carlson's conics (`λ = 2`, `r = 1`) are components of reducible fibres: four rational components
     over `Q(√3)` per fibre.
   - `λ` is labelled as the parameter of the dual pencil, separate from the ruling parameter.
3. **The local rule after (★★)** (§2). The uniform identity `δ_{C,T}² = 2C̄_T² − 4(C⁺_T·C⁻_T)` is now
   stated on `W̃_T` and its base, with the branch crossings blown up.
   - For singular `C̄`, extra sheet intersections can lie off the branch locus and also on it. The
     referee's example is `(x − y²)² = xy⁶`, with order 8 against branch intersection 4.
   - Proposition G (c) now defines the normal quotient `W_T` and its resolution, takes the pull-back
     from `W_T`, and restricts to non-empty relations.
4. **The sentence in §2.5 of `REPORT.md`** is limited to the negative part of the classification. The
   census contains the `7h` conic lift with `Y² = 0`, and Theorem M governs that case.
5. **Bounds and the Auel–Singer count.**
   - Miyaoka 1.3 (ii) gives `K·Y ≤ 331` (genus 0) and `≤ 335` (genus 1) for negative curves on seven
     squares (955 / 959 on eight). These now replace 441 / 447 in `PART2.md` (Theorem N, the enumeration
     range, Next) and in `REPORT.md` (§2.5, item 7, Next).
   - The del Pezzo computation is now cited as a **correction of Auel–Singer's line count to 1,144**
     (76 and 22 projections with one and two kept collinear triples, against their 77 and 21). It is
     also cited as a field computation for the components, kept separate from their 384 classes and
     from the full nine-square `NS`.
6. Also from the same report:
   - Theorem M (ii) now carries the distinct-conjugate clause, and allows possible base points when
     `Y² > 0`.
   - The status labels of Theorems N, F′, M, F″ and Proposition G now read "independently refereed",
     with the referee's qualifications.

## State for resumption

**Complete.**
- Item 1 for `7a`–`7h`: the tables of §1.3, from `data/fibres.json`, `data/fibres_check.json` and
  `data/fibres_table.json`.
- The `NS` field for `8a`, `8b`, `8c` and `9a` (§3).
- Corollary D and its census test (§4).
- All corrections (§5).

**Half done.**
- `fibration_classes.py` (§2): written, not run to completion. The only attempt was `7b` with `EMAX = 8`.
- Fibrations other than the quadric ones are not classified on `X̃_A`. This is the real gap left by
  Theorem M.

**Best idea for the uncovered cases: classify them on the six-square K3 surfaces.**

The uncovered curves are those of genus ≤ 1 with `Y² ≥ 0` that do not lie over `K_A`-rigid data. On
`X̃_A`, which is of general type, there is no tool to list fibrations or moving curves of genus ≤ 1.
Corollary D moves the problem, for every smooth plane image, to a K3 surface `S = X̃_{A∖c}`. There the
tools exist:
- by Piatetski-Shapiro–Shafarevich, every primitive nef isotropic class is an elliptic pencil;
- nefness is decided by the (−2)-curves, through Vinberg's algorithm;
- the elliptic fibrations are finite up to `Aut(S)` (Sterk);
- rational curves are controlled class by class.

The reduction, in three steps:
1. **`Y² = 0`** (the case of Theorem M). Then `Y′² = 0` and `p_a(Y′) = 1`, so `Y′` is a fibre, or a
   component of a singular fibre, of an elliptic fibration `|F|` on `S`.
   - So `Y` is a special fibre of the pull-back fibration on `X̃_A`. Its general fibre has genus
     `1 + F·D_c/2`.
   - The special fibres are those where `D_c|F_t` has at most 4 odd points (`b ≤ 4`), or none when
     `F_t` is smooth.
   - This is exactly the problem of §1, with the quadric pencils replaced by all elliptic pencils of
     `S`. The machinery of `fibres.sage` (odd places, `r`, `B`, `κ`, Theorem L filter) applies to it
     unchanged.
2. **Degree order.** `K·Y = D_c·Y′ = D_c·F`. So enumerating elliptic fibrations of `S` by `F·D_c`
   enumerates the uncovered `Y² = 0` curves by degree on `X̃_A`.
   - For each bound the list is finite, by Hodge index on `S` (`D_c² = 32`): the form
     `(v·D_c)² − 16v²` is positive definite on `NS(S)`, and it equals `(F·D_c)²` on isotropic `F`.
   - The quadric fibrations of §1 have `K·F = 8`. The `e_c`-stable ones should reappear at
     `F·D_c = 8`. That is the first sanity check.
3. **`Y² > 0`.** Then `Y′² = Y²/2 > 0`, and `Y′` is a rational or elliptic curve in a big linear system
   on `S`. The condition `b ≤ 4` means that `Y′` is tangent to `D_c` at all but ≤ 4 of its intersection
   points.
   - Expectation, unproved: such contact curves are rigid in each class. Their fields are then bounded
     by the field of `NS(S)`, which lies in `Q(ζ₂₄)` (`ns_field.py`), as in Theorem F.

**How to start.**
- (a) For one surface, say `7h` with its free cell from `data/free_cells.json`, build a Gram matrix of
  `NS(X̃_{A∖c})` by the recipe of `surfaces/picard/k3_lattice.sage`:
  - `h`;
  - the node curves, i.e. the `D4` configurations at the kept triple points of `A ∖ c`;
  - the components over the split lines and conics;
  - and the class `D_c = 2h` (pull-back of the line `c`). Here `h` is the hyperplane class of
    `S ⊂ P⁵`, with `h² = 8`.
  - Check the rank against `surfaces/picard/picard_numbers.json`.
- (b) Adapt `fibration_classes.py`: replace `K` by `D_c` and the form by `(v·D_c)² − 16v²`. List the
  isotropic `F` with `F·D_c ≤ 16`, raising the bound later. Keep the nef ones (Vinberg, or
  non-negativity on all explicit (−2)-curves as a first filter).
- (c) For each `F`, write the pencil explicitly (two sections of `O(F)`). Then run the special-member
  analysis of `fibres.sage` on the plane images of its fibres.
- Kill criterion: if everything up to `F·D_c = 64` lies over `K_A` and fails Theorem L, the method
  bounds the uncovered `Y² = 0` cases by degree but does not close them. Report that bound.

**A second idea, prize-directed.**
- Each rank-4 pencil has two members through `P₀`, possibly conjugate: the conics tangent to the four
  lines of `T` and through `P₀`. Their genus-5 fibres contain rational points over `P₀`.
- When `c_T` is a square (50 of the 78 four-sets), these fibres are curves over `Q`. Their Jacobians
  split, by Kani–Rosen, into the Jacobians of the elliptic and genus-2 quotients by subgroups of the
  sign group.
- A quotient of rank 0 determines the rational points of the fibre, i.e. all magic squares with seven
  square entries on that conic.
- This is finite and explicit, but it gives points, not curves. Use it only if the prize is to be
  attacked through rational points.

## Reproduce (from the repository root)

| command | output | time |
|---|---|---|
| `sage exotic/second/scripts/fibres.sage` | `data/fibres.json` (§1) | 3 min |
| `.venv/bin/python exotic/second/scripts/fibres_check.py` | `data/fibres_check.json` (§1.2) | 1 min |
| `.venv/bin/python exotic/second/scripts/fibres_table.py` | `data/fibres_table.json`; tables of §1.3 on stdout | 10 s |
| `.venv/bin/python exotic/second/scripts/ns_field_89.py` | `data/ns_field_89.json` (§3) | 1 min |
| `.venv/bin/python exotic/second/scripts/free_cells.py` | `data/free_cells.json` (§4) | 1 min |
| `.venv/bin/python exotic/second/scripts/fibration_classes.py NAME EMAX OUTDIR` | `OUTDIR/fib_NAME.txt` (§2, not run to completion) | > 10 min for `7b`, 8 |

## Statements for Lean

No new draft. Candidates, all finite checks:
- the arithmetic of Corollary D: `2g − 2 = 2(2g′ − 2) + b` with `g, g′ ∈ {0, 1}` and `b ≥ 0` even forces
  the three triples;
- the per-curve genus values `1 + 2^{r−2}(B − 4)` of the §1.3 tables, from the recorded `(r, B)`;
- the polynomial identity placing the `7h` census conic in the tangential pencil at `λ = 32/41`, which
  `PART2.md` §1.3 already states.
