# Names of the configurations, and what "degenerate" means

The shared vocabulary for all tracks. Machine-readable versions:

- `configurations.json`: cells, orbits, stabilisers, triple points.
- `names.json`: literature labels, checked by `names.py` against the published pictures.

Derivations are in `REPORT.md` §2 and §9.

## Conventions

A square is (m : S : D). Cell (i, j) with i, j ∈ {−1, 0, 1} has entry m + iS + jD. The board layout:

```
m+S     m−S−D   m+D            (1,0)    (−1,−1)  (0,1)
m−S+D   m       m+S−D    =     (−1,1)   (0,0)    (1,−1)
m−D     m+S+D   m−S            (0,−1)   (1,1)    (−1,0)
```

- **Board picture.** Rows top to bottom, separated by `/`. `S` marks a cell required to be a square;
  `.` marks a released cell.
- **Name.** k (the number of square cells) plus a letter, one name per orbit of the 8 board symmetries.
  Representatives and the naming rule are in `configurations.json`.
- **Grid vs board.** In the (i, j)-grid, the board's edge midpoints are the grid corners (±1, ±1); the
  board's corners are the grid edge midpoints.
- **Symmetries.** The "16 symmetries" of `prior/squares/` are these 8 with or without m ↦ −m. That map
  equals the 180° rotation projectively, so the names are the same.
- **Nodes.** The surface X_A has 2^(k−4) nodes above each triple point of A, i.e. above each grid line
  (row, column or diagonal of the (i, j)-grid) whose three cells are all square.

## Seven and eight squares

| name | released (i,j) | board | Boyer | nodes | notes |
|---|---|---|---|---|---|
| 7a | (−1,0) (1,0) | `.SS/SSS/SS.` | 7.VI | 40 | two opposite board corners; most nodes |
| 7b | (−1,−1) (−1,0) | `S.S/SSS/SS.` | 7.IV | 32 | **Bremner–Sallows**: the known square, non-squares at (−1,0), (−1,1) |
| 7c | (−1,0) (0,−1) | `SSS/SSS/.S.` | 7.V | 32 | two board corners on one side |
| 7d | (−1,−1) (−1,1) | `S.S/.SS/SSS` | 7.II | 24 | two adjacent board edge midpoints |
| 7e | (−1,−1) (0,1) | `S../SSS/SSS` | 7.III | 24 | board edge midpoint + adjacent corner |
| 7f | (−1,−1) (1,1) | `S.S/SSS/S.S` | 7.I | 24 | **hourglass** (Buell); 32 conics over Q(√3) (Michaud-Rodgers) |
| 7g | (−1,0) (0,0) | `SSS/S.S/SS.` | 7.VIII | 24 | **centre released** + board corner |
| 7h | (−1,−1) (0,0) | `S.S/S.S/SSS` | 7.VII | 16 | **centre released** + board edge midpoint |
| 8a | (−1,0) | `SSS/SSS/SS.` | 8.II | 96 | a board corner released |
| 8b | (−1,−1) | `S.S/SSS/SSS` | 8.I | 80 | a board edge midpoint released |
| 8c | (0,0) | `SSS/S.S/SSS` | 8.III | 64 | **centre released**; Bremner's eight-square family over Q(√3) |
| 9a | — | `SSS/SSS/SSS` | — | 256 | the nine-square surface |

Board pictures show the orbit representative; Boyer draws other members of the same orbit, e.g.
Bremner's square has its non-squares at (−1,1) and (−1,0), board positions (row 2, col 1) and (3, 3).

Square-centre configurations, in Boyer's sense, are 7a–7f, 8a and 8b; centre-released ones are 7g, 7h
and 8c.

## Six squares

Bremner's labels I–XVI are from *On squares of squares II*, Acta Arith. 99 (2001), p. 290. Auel–Singer
(arXiv:2609.09351, Table 2) number their orbits 1–16 in the same order. ρ is the geometric Picard number
of the K3 surface, as listed in their Table 2.

| name | released (i,j) | board | Bremner / A–S orbit | nodes | ρ (A–S) | notes |
|---|---|---|---|---|---|---|
| 6a | (−1,−1) (−1,0) (0,−1) | `S.S/SSS/.S.` | IV / 4 | 12 | 20 | ≅ 6c over Q(√−2); K3 piece shared with the cuboid surface |
| 6b | (−1,−1) (−1,0) (1,0) | `..S/SSS/SS.` | XI / 11 | 12 | 19 | |
| 6c | (−1,0) (0,−1) (0,1) | `SS./SSS/.S.` | VI / 6 | 12 | 20 | ≅ 6a over Q(√−2) |
| 6d | (−1,−1) (−1,0) (−1,1) | `S.S/.SS/SS.` | XIII / 13 | 8 | 20 | ≅ 6k over Q |
| 6e | (−1,−1) (−1,0) (0,0) | `S.S/S.S/SS.` | XV / 15 | 8 | 18 | centre released |
| 6f | (−1,−1) (−1,0) (0,1) | `S../SSS/SS.` | X / 10 | 8 | 19 | ≅ 6j over Q(√−2) |
| 6g | (−1,−1) (−1,0) (1,−1) | `S.S/SS./SS.` | VIII / 8 | 8 | 18 | |
| 6h | (−1,−1) (−1,0) (1,1) | `S.S/SSS/S..` | VII / 7 | 8 | 19 | ≅ 6i over Q |
| 6i | (−1,−1) (−1,1) (1,−1) | `S.S/.S./SSS` | XIV / 14 | 8 | 19 | ≅ 6h over Q |
| 6j | (−1,0) (0,−1) (0,0) | `SSS/S.S/.S.` | XII / 12 | 8 | 19 | centre released; ≅ 6f over Q(√−2) |
| 6k | (−1,0) (0,0) (1,0) | `.SS/S.S/SS.` | II / 2 | 8 | 20 | centre released; ≅ 6d over Q |
| 6l | (−1,−1) (−1,1) (0,0) | `S.S/..S/SSS` | XVI / 16 | 4 | 19 | centre released |
| 6m | (−1,−1) (−1,1) (1,0) | `..S/.SS/SSS` | I / 1 | 4 | 19 | |
| 6n | (−1,−1) (0,0) (0,1) | `S../S.S/SSS` | IX / 9 | 4 | 18 | centre released |
| 6o | (−1,−1) (0,1) (1,0) | `.../SSS/SSS` | V / 5 | 4 | 20 | a full board row released |
| 6p | (−1,−1) (0,0) (1,1) | `S.S/S.S/S.S` | III / 3 | 0 | 20 | centre released; Bremner's smooth K3; a Kummer surface |

Our own Frobenius computations (`REPORT.md` §6.2) agree with every ρ in this table:
- proven for 6a, 6c, 6e, 6g and 6p;
- for 6n, proven 17 ≤ ρ ≤ 18;
- consistent for the rest.

## What "degenerate" means (REPORT.md §9)

**Degeneracy locus.** Δ ⊂ P² is the union of 17 lines:

- the 9 cell lines m + iS + jD = 0, where an entry is zero;
- the 8 coincidence lines l_c = l_d, where two entries are equal. These are aS + bD = 0 for
  (a, b) ∈ {(1,0), (0,1), (1,1), (1,−1), (1,2), (2,1), (1,−2), (2,−1)}, all through the constant square
  (1 : 0 : 0).

Equivalently, Δ is the zero set of the degree-17 form

  F_Δ = Π_{i,j} (m + iS + jD) · S · D · (S+D)(S−D)(S+2D)(S−2D)(2S+D)(2S−D).

**Lemma.** For a rational point (m : S : D), the nine entries are nonzero and pairwise distinct iff
F_Δ ≠ 0 there.

**Definition.** An integral curve C on the resolved surface X̃_A is *degenerate* if F_Δ vanishes
identically on its image in the plane. That is, C is contracted to a point (an exceptional curve), or
its image is one of the 17 lines.

**All nine cells, not only the square cells A.** A magic square needs nine distinct entries, so a zero
or a repeated entry in a non-square cell disqualifies a point just as much. The `lines.json` field
`degenerate_all_nine` uses this definition; `degenerate_within_A` uses only the lines involving cells
of A.

**Arithmetically inert (optional refinement).** A curve can have only finitely many rational points for
a cheap reason:
- it is not defined over Q; or
- along it two square cells c, d ∈ A have a constant ratio l_c/l_d = κ ∉ Q*², the *fixed-ratio
  obstruction* (`REPORT.md` §7, `PART2.md` §5).

Every non-degenerate genus ≤ 1 curve over a line on the 7-, 8- and 9-square surfaces is inert.

**Classification target.** For each A with |A| ≥ 7: every integral curve of geometric genus ≤ 1 on X̃_A
is degenerate, or lies in an explicit finite list L_A of curves given by equations over a number field.
For rational points only the members of L_A that are defined over Q and not inert matter.
