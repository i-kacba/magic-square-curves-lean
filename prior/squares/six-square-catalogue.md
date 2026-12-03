> **Unrefereed import.** Copied from the note `WitnessDoubleSeed.md` of the owner's earlier squares attack (paused December 2026; previously unpublished; work done by AI agents under the direction of [@i-kacba](https://github.com/i-kacba)). The text is sanitised and otherwise unchanged: links to material that was not imported are replaced by plain text. The catalogue itself is in [six-square-catalogue.txt](six-square-catalogue.txt), produced by [scripts/six_square_catalogue.py](scripts/six_square_catalogue.py). Where the note says that something is kernel-checked or checked in Lean, that check was made in the earlier project (Lean 4.33.1) and has not yet been ported to this repository. The earlier board `m+a, m−a−b, m+b / m−a+b, m, m+a−b / m−b, m+a+b, m−a` is our layout with **a = S, b = D**. Status labels: [REPORT.md](REPORT.md).

# Lines through two distinct six-square grids

Both source catalogues are replayed from their exact construction.
The straight pencil supplies 46 normalized grid orbits and the
tangent conics supply 52. With center normalized to `M=1`,
each orbit is represented by the two sorted positive absolute
corner offsets. We fix the orientation of the first seed and
use all eight signed swaps of the second, covering the relative
dihedral alignments of distinct orbits.

Write `P,Q` for the two normalized points. A common square field
has value `c_i>0` at `P` and `r_i>0` at `Q`. On the line with
parameter `t` rising from `P` to `Q`, its value is

```text
F_i(t)=c_i+(r_i−c_i)t.
```

It is constant precisely when `r_i=c_i`. Two varying fields
have the same zero precisely when `r_i/c_i=r_j/c_j`. In that
case the quotient `F_i/F_j` is the constant `c_i/c_j`, a square.
Distinct nonzero normalized slopes contribute independent square
roots. Lines through any dihedral image of Bremner's original
seed are removed, together with fixed normalized corner offsets
`±5544/7225`. [Pencil catalogue](lines-through-bremner.md) · [Conic catalogue](tangent-conics.md) · Fixed-corner proof (earlier note `Corner5544.md`, not imported)

## Exact alignment census

Among the 38,024 alignments, 8,377 share fewer than three
noncentral squares. Of the rest, 448 lie on excluded lines.
The remaining 29,199 alignments have the following signatures.

| Common noncentral squares | Independent factors | Alignments |
| ---: | ---: | ---: |
| 3 | 3 | 17,552 |
| 4 | 4 | 10,491 |
| 5 | 5 | 1,156 |

There are zero constant common fields and zero mergers in
these alignments. Hence the sought three-factor curve retaining
at least five specified squares does not occur in the two
catalogues. In the previous one-seed pencil, lines could instead
be chosen through prescribed branch intersections and force six
specified squares in genus one. Exact census (output log of the earlier project, not imported) · Root-merger criterion (Lean module `WitnessDoubleSeed.lean` of the earlier project, not yet ported)

## Mixed elliptic lift

Choose three common varying fields with distinct zeros. After
multiplying all three by a common square, write their integer
coefficients as `c_i,d_i`. The square clears the square-root
denominators at both endpoints. Put `K=d₁d₂d₃`. The monic
elliptic model is

```text
X=Kt,  Y²=(X+Kc₁/d₁)(X+Kc₂/d₂)(X+Kc₃/d₃).
```

The endpoint elliptic points have abscissae `0,K`. On the
full split 2-descent they have the same Kummer character
because both endpoint evaluations of each field are squares.
The four evaluated combinations are `P+2Q`, `P−2Q`, `2P+Q`,
`2P−Q`. Each retains the three common squares and the center.
Lutz–Nagell on the integral short model tests infinite order
via a nonintegral doubled abscissa. Where this test is
inconclusive, the program tests orders 1 through 8, the
individual torsion bound for rational full 2-torsion. The
program checks positivity, pairwise distinctness and the
normalized dihedral orbit of every output. Square denominators
are cleared after the normalized tests.
Cubic identity (Lean module `WitnessBremnerPencil.lean` of the earlier project, not yet ported) · [Split descent](https://doi.org/10.1007/978-0-387-09494-6)

## Finite construction range and control

For each source pairing (pencil–pencil, pencil–conic,
conic–conic), we took twelve aligned pairs with the largest
number of common fields, then the smallest maximum endpoint
height, with total height and lexicographic coordinates as
tie breakers. The height of an endpoint is the maximum of the
absolute reduced numerators and the positive reduced denominators
of its two offsets. All 36 selected alignments share five
noncentral squares. For each one, the ten triples give ten
models, for a total of 360 models and 1,440 mixed combinations.

All 720 endpoint occurrences have infinite order. The mixed
combinations all have finite nonbranch abscissae. There are 305
outside the positive chamber. All 1,135 remaining boards are
noncolliding and distinct up to dihedral symmetry from both
catalogues, Bremner's seed, and one another. Each has exactly
four square cells, the center and the three forced squares.
Thus this finite mixed experiment produces no seven-square or
complete grid. [Replay](scripts/double_seed.py) · Exact run (output log of the earlier project, not imported)

The smallest-height tied control uses two points from the
straight-pencil catalogue, forces the fields `1+a`, `1+a+b`
and `1+a-b`, and takes `2P+Q`. The integer center root in the
recovered board is

```text
19250658279420838677973268153823084550343606237566197052651644228290825
```

The exact endpoint coordinates, line parameter and integer
matrix are in the log. Lean checks the five shared square
fields of that pair, both endpoint equations on the cubic,
the mixed abscissa on the unscaled model, and the recovered
integer grid. It verifies all eight line sums, positivity,
distinct entries and exactly four squares. The normalized
coordinate height and integer center root have separate
roles in the experiment, which has no center-height cutoff.
Control (Lean module `WitnessDoubleSeed.lean` of the earlier project, not yet ported) · Kernel audit (output log of the earlier project, not imported)
