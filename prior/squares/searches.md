# Searches of the earlier squares attack, and the ranges it recorded

Results of the owner's earlier squares attack (paused December 2026; previously unpublished; work done
by AI agents under the direction of [@i-kacba](https://github.com/i-kacba)). This page collects, from
several notes of that attack and its working manuscript, the exhaustive searches that matter for boards
with seven, eight or nine square cells. Written for this repository from those notes; wording of the
statements follows the sources. Coordinates: cell (i, j) has value `m + iS + jD`; the earlier notes call
the centre root `e` (so `m = e²` for a square centre) and the steps `a = S`, `b = D`.

Labels: **computed (replayed here)**: the script is in [`scripts/`](scripts/) and was re-run from this
repository with identical output; **computed (earlier project)**: an archived exact computation of the
earlier attack whose program was not imported; **external report**: someone else's computation, as reported
by them and not reproduced by anyone in this project.

## Searches by the earlier attack

| Search | Exact range | Result | Label |
|---|---|---|---|
| Archived square-centre run | centre root `e ≤ 20,000` (also an earlier run to `e ≤ 6,000`) | 32 (resp. 10) ordered seven-square records, all of them scalings of Bremner's board (the multiples `k ≤ ⌊e_max/425⌋` with `gcd(k,6) = 1`, two axis orders each); no board with eight or nine square cells | computed (earlier project) |
| Graph of roots whose pairwise quadratic mean is a square (a nine-square board would give a 4-clique with a balanced matching on its four edge cells) | all roots `≤ 5,000,000` | 8,602,700 edges, 52,888 triangles (350 with root gcd 1), **no 4-clique**; at `2,000,000`: 3,209,616 / 21,034 / 234 / 0 | computed (replayed here: [`scripts/four_edge_mean_graph.cpp`](scripts/four_edge_mean_graph.cpp), `g++ -O2 -std=c++20`, argument = root bound; both bounds reproduced, under a second each) |
| Edge and corner prime filters on archived partial boards | `e ≤ 5,000,000` | 197 primitive partial configurations left | computed (earlier project) |
| Edge-pair sieve (centre support, balance, local tests at the centre primes, 2 and 3, six character tests, corner prime positions) | `e ≤ 30,000,000` | 27,011 → 516 → 6 → 0 coprime pairs | computed (earlier project) |
| Exact additive offset triples `x + y = z` in one set D(e) (the "hourglass", forced by nine squares) | `e ≤ 2·10⁶` | none in 2,973,704 base pairs | computed (earlier project) |
| Lines and conics through Bremner's point, two-seed lines, conics and coupled residual roots, value pencils | see [lines-through-bremner.md](lines-through-bremner.md), [tangent-conics.md](tangent-conics.md), [six-square-catalogue.md](six-square-catalogue.md), [value-pencils.md](value-pencils.md) | at most six square cells on a board with distinct entries; the only seven-square hits of the coupled-seed sieve have `a = b` (repeated entries) | computed (lines, conics and catalogue replayed here) |
| Rank-four Gaussian lattice of offset pairs | box `[−5,5]⁴` of exponent vectors | 6,977,507 positive distinct boards, every one with exactly five square cells | computed (earlier project) |
| Rank-one configurations on one axis curve `E_n: y² = x³ − n²x` (three abscissae in progression, multipliers `≤ 20`, every twist and torsion translate) | multipliers `k_i ≤ 20` | no admissible solution | computed (earlier project; PARI with planted-root controls) |

## External searches recorded by the earlier attack (not reproduced)

| Source | Range as reported | Reported result | Label |
|---|---|---|---|
| Chaffin (2019), benchaffin.com/magic-squares | square centre **entry** `≤ 10²⁸` (centre root `≤ 10¹⁴`); non-square centre entry `≤ 10¹⁴` | no board with seven or more square cells other than Bremner's and its symmetries and scalings | external report |
| Schwarz (2026), github.com/uwe-schwarz/magic-squares-of-squares | all offsets at every centre root `e ≤ 5·10⁸` | no distinct triple with a signed relation of type (1,1,1) or (2,1,1). Since eight square cells with a square centre force at least three complete opposite pairs, and any three of `a, b, a+b, \|a−b\|` satisfy such a relation, this excludes eight-square boards with a square centre in that range | external report (the implication is elementary, written in the earlier notes, unrefereed) |
| MagicNumbers (labs.ofertiber.com/magic-square, report of 4 Oct 2026) | centre root `e ≤ 10¹⁵` | no nine-square board | external report |
| Buell (as reported by Bremner) | hourglass, centre entry `< 25·10²⁴` | no hourglass | external report |
| mystimath (github.com/mystimath/magic-square-of-squares-3x3) | all nine roots `≤ 10⁶` | no nine-square board | external report |
