# Invariants of the surfaces of magic squares with k square cells (k = 6, 7, 8, 9)

Stage II, part 1 (geometry track). Everything here is reproducible from the scripts in this folder;
`configurations.json` is the shared list of named configurations for all other tracks.

## Outcome

1. **Configurations.** The projective automorphism group of the nine-line arrangement is exactly the
   board group D4 (order 8), over Q and over any algebraically closed field of characteristic 0.
   Its orbits on k-subsets of cells number 1, 3, 8, 16, 23, 23, 16, 8, 3, 1 for k = 0, …, 9; the
   28 orbits with k ≥ 6 are named `6a`…`6p`, `7a`…`7h`, `8a`…`8c`, `9a` (table in §2). Bremner's square
   lies on `7b`. For k ≥ 7, two surfaces X_A, X_A' are isomorphic over a field F exactly when the
   sub-arrangements are projectively equivalent with all scaling ratios squares in F. No two of the
   eleven seven- and eight-square configurations are equivalent, so these eleven surfaces are pairwise
   non-isomorphic even over Q̄. Among the six-square K3 surfaces, `6a`≅`6c` and `6f`≅`6j` hold over
   Q(√−2), and `6d`≅`6k` and `6h`≅`6i` hold over Q. *[computer algebra (exact) + written proof, independently refereed; for k = 6 a polarised statement, §2]*
2. **Singularities.** X_A is a complete intersection of k − 3 quadrics in P^(k−1). Its only singular
   points are 2^(k−4) ordinary double points over each triple point of the sub-arrangement. That gives
   40 / 32 / 32 / 24 / 24 / 24 / 24 / 16 nodes for `7a`…`7h`, 96 / 80 / 64 for `8a`…`8c`, and 256 for
   `9a`. *[written proof, independently refereed; checked by brute-force Jacobian computations over F_5, F_7, F_11]*
3. **Invariants** of the minimal resolution X̃_A depend only on k, not on A. They agree across three
   independent methods and with exact point counts:
   - k = 7: K² = 16, c₂ = 80, χ = 8, p_g = 7, q = 0, h^{1,1} = 64.
   - k = 8: K² = 128, c₂ = 256, χ = 32, p_g = 31, q = 0, h^{1,1} = 192.
   - k = 9: K² = 576, c₂ = 768, χ = 112, p_g = 111, q = 0, h^{1,1} = 544.
   - k = 6: a K3 surface.

   For k ≥ 7, X̃_A is minimal of general type and X_A is its canonical model. For k = 7 the canonical
   map is the given embedding in P^6, with an explicit basis of H^0(K) by G-eigenforms.
   c₁² − c₂ = −64, −128, −192 < 0. *[written proof, independently refereed + computer algebra]*
4. **Finiteness theorems.** Only `9a` is covered by a published quasi-hyperbolicity theorem
   (Bruin–Thomas–Várilly-Alvarado, 256 ≥ 217 nodes). For the seven- and eight-square surfaces, none of
   the named global sufficient criteria applies: Bogomolov, Miyaoka 2008's uniform genus-only bounds,
   BTVA, Roulleau–Rousseau and corrected Bogomolov–De Oliveira (§8). By Miyaoka's bound a nodal complete
   intersection of these types has at most 49 (k = 7) or 142 (k = 8) nodes, while BTVA needs 73 / 145 and
   Roulleau–Rousseau needs 86 / 171. No finite cover of a seven-square surface that is étale off the
   nodes has c₁² > c₂: the best case, `7a`, has orbifold K² − c₂^orb = −4. The double cover branched
   exactly at the nodes exists for `8a` (96 nodes) and `9a` and has c₁² > c₂ there. For `8a` this gives
   finiteness only for genus ≤ 1 curves that meet the nodes boundedly often; a referee's partial BTVA
   bound adds finiteness for genus ≤ 1 curves through at most 26 distinct nodes (§8, unrefereed).
   Lu–Miyaoka bound K·C for curves with few ordinary nodes on every surface. *[written proof,
   independently refereed, from published theorems]*
5. **Curves over lines: complete list, and no seven-square family on any line.**
   - The reduced components dominating any line of the plane are isomorphic smooth curves (they may meet
     each other). Explicit formulas give their genus, self-intersection and canonical degree.
   - The 69 lines through two multiple points of the arrangement are the candidates for a lift of genus
     ≤ 1. Exactly 41, 17 and 3 of them have such a lift on some seven-, eight- and nine-square
     configuration respectively. On every seven-square surface some carry non-degenerate curves of
     genus 1, and on `7c` and `7d` also of genus 0.
   - **Each such non-degenerate curve of genus ≤ 1 has only finitely many rational points.** Over the
     line, two entries of A are in a fixed non-square ratio, e.g. −1, ±2, ±3 or 6.
   - Hence, for |A| ≥ 7, every line of the plane other than the 17 degeneracy lines contains only
     finitely many rational points that are A-square points. Isolated boards on lines of high genus are
     not excluded. *[written proof, independently refereed + exact computation; Faltings for n ≥ 5]*
6. **Picard numbers.** H²(X̃_A) splits into G-eigenpieces. The transcendental part comes only from the
   six-line K3 double planes (and, for k ≥ 8, the eight-line double planes), so
   ρ(X̃_A) = b₂ − Σ T(pieces).
   - Proven: ρ = 18 for the K3 pieces `6e` and `6g`, and 17 ≤ ρ ≤ 18 for `6n`, by reduction mod 5, 11
     and 7, checked twice.
   - Proven: ρ = 20 for `6a`/`6c`, transferred from Stoll–Testa's cuboid surface, and for `6p`, a
     Kummer surface with CM by Q(√−3).
   - Consequences: ρ(X̃_A) ≤ 60 for `7b`, `7d`, `7e` and ≤ 56 for `7g`, `7h`. Those five seven-square
     surfaces do **not** have maximal Picard number 64, unlike the cuboid surface.
   - For the nine-square surface, **ρ ≤ 496**. This contradicts the lower bound ρ ≥ 518 of Auel–Singer
     (arXiv:2609.09351, Theorem 3). Their own Table 2 of six-square K3 Picard ranks, which our
     independent computations reproduce, gives ρ ≤ 456 by the same decomposition. Either Theorem 3 or
     this decomposition is wrong; it needs a referee (§6.4). *[computer algebra + written proof,
     unrefereed]*
7. **"Degenerate"** is defined in §9 by the 17 degeneracy lines (zero or repeated entry among all nine
   cells), with a degree-17 polynomial F_Δ that makes the definition checkable.

Throughout, A ⊂ {−1,0,1}² is a set of k cells, l_c = m + iS + jD for c = (i, j), G = (Z/2)^{k−1} acts
by sign changes of the coordinates x_c, π: X_A → P² is the quotient, P̂ is P² blown up at the
triple points of A, and X̃_A → X_A is the minimal resolution.

## 1. Setting

The board layout (rows top to bottom) puts cells (i, j) as

```
(1,0)    (-1,-1)  (0,1)          m+S     m-S-D   m+D
(-1,1)   (0,0)    (1,-1)    =    m-S+D   m       m+S-D
(0,-1)   (1,1)    (-1,0)         m-D     m+S+D   m-S
```

so the board symmetries act on (i, j) as the symmetries of the square {−1,0,1}², fixing the centre.
In `configurations.json`:

- rotation by 90° clockwise is (i, j) ↦ (−j, i);
- the transpose is (i, j) ↦ (i, −j);
- a configuration is drawn as `board`, three rows joined by `/`, with `S` marking a square cell.

In the (i, j)-grid, the board's edge-midpoint cells (1,±1), (−1,±1) are the grid corners. The board's
corner cells are the grid edge midpoints.

X_A ⊂ P^{k−1} is cut out by the quadrics Σ_c r_c x_c² = 0, one for each linear relation Σ r_c l_c = 0
(a (k−3)-dimensional space; `arrangement.relations`). The map π sends x to the point where
l_c ∝ x_c².

The full arrangement has 8 triple points and 12 double points. The triple points correspond to the 8
collinear triples of the grid (3 rows i = const, 3 columns j = const, the diagonals i = ±j), at the points
(−a:1:0), (−b:0:1), (0:1:−1), (0:1:1). *[exact computation, `arrangement.py`]*

## 2. Symmetries and the named configurations

**Proposition 2.1** *(written proof, independently refereed; exact check).* Every projective automorphism of P²
preserving the nine cell lines is one of the 8 board symmetries. This holds over Q, over Q̄ and over
F̄_p for p ≥ 5.

*Proof.*
- The centre line is the only one through four triple points.
- Lines through three triple points are grid corners; lines through two are grid edge midpoints.
- An automorphism therefore fixes the centre and permutes the four corner lines, which are in general
  position. A projective map is determined by the images of four general lines, so the automorphism
  is one of at most 24 maps.
- It must also preserve the pairing of opposite corners. The lines of two opposite corners, e.g.
  (1,1) and (−1,−1), meet at a diagonal triple point (0:1:∓1) on the centre line m = 0. The lines of two
  adjacent corners, e.g. (1,1) and (1,−1), meet at a row or column triple point such as (−1:1:0), off it.
  Of the 24 maps, only the 8 board symmetries preserve this pairing.
- A map sending four Q-rational lines to Q-rational lines is defined over Q.
- For p ≥ 5 the reduction keeps the combinatorics, because every 3×3 minor of the dual points lies in
  {0, ±1, ±2, ±3, ±4}.

`configurations.py` confirms this by searching all frame maps: exactly 8. ∎

*Relation to the "16 symmetries" of `prior/squares/` (`tangent-conics.md`, `two-axis-*.md`,
`conic-lists.txt`, `scripts/compare_conic_lists.py`).* Those 16 are **linear** maps of (m, S, D): the 8
board symmetries acting on (S, D), each with or without m ↦ −m. The map m ↦ −m sends l_{(i,j)} to
−l_{(−i,−j)}. Projectively, (−m : S : D) = (m : −S : −D), so m ↦ −m is the board rotation by 180°, and
the extra eight linear maps are −1 times the eight board symmetries. The group has order 16 in GL₃(Q),
contains −I, and acts on P² through its quotient of order 8.

For the earlier attack's purposes the two counts give the same results:
- the extra eight act on cells, configurations, plane curves and the surfaces X_A exactly as the board
  symmetries do;
- a homogeneous form satisfies f(−m, S, D) = ±f(m, −S, −D);
- on X_A the overall sign −1 is absorbed by projective scaling.

So closing a list of conics under the 16 or under the 8 gives the same list.

**Configurations.** The orbits of the 8 symmetries on k-subsets number 1, 3, 8, 16, 23, 23, 16, 8, 3, 1
(k = 0…9). The orbits for k ≥ 6 are named by k and a letter, sorted by number of triple points
(descending) and then by the lexicographically smallest released set. Each orbit's representative is
its member whose released set is lexicographically smallest (rule recorded in the JSON).

Columns of the table:

- "Aut(arr)" is the full group of projective self-maps of the k-line sub-arrangement. It can be larger
  than the D4-stabiliser; "twist-free" counts the self-maps whose scaling ratios ν_c are all in one
  square class, i.e. those that lift to X_A over Q.
- Stabiliser elements: 1, r90/r180/r270 (rotations), tr, atr (transposes), lr, ud (mirrors).

| name | released cells (i,j) | board | orbit | stabiliser | Aut(arr) (twist-free) | t2 | t3 | nodes |
|---|---|---|---|---|---|---|---|---|
| 6a | (-1,-1) (-1,0) (0,-1) | `S.S/SSS/.S.` | 4 | lr,1 | 6 (6) | 6 | 3 | 12 |
| 6b | (-1,-1) (-1,0) (1,0) | `..S/SSS/SS.` | 8 | 1 | 3 (1) | 6 | 3 | 12 |
| 6c | (-1,0) (0,-1) (0,1) | `SS./SSS/.S.` | 4 | tr,1 | 6 (2) | 6 | 3 | 12 |
| 6d | (-1,-1) (-1,0) (-1,1) | `S.S/.SS/SS.` | 4 | tr,1 | 8 (4) | 9 | 2 | 8 |
| 6e | (-1,-1) (-1,0) (0,0) | `S.S/S.S/SS.` | 8 | 1 | 1 (1) | 9 | 2 | 8 |
| 6f | (-1,-1) (-1,0) (0,1) | `S../SSS/SS.` | 8 | 1 | 2 (1) | 9 | 2 | 8 |
| 6g | (-1,-1) (-1,0) (1,-1) | `S.S/SS./SS.` | 8 | 1 | 1 (1) | 9 | 2 | 8 |
| 6h | (-1,-1) (-1,0) (1,1) | `S.S/SSS/S..` | 8 | 1 | 2 (2) | 9 | 2 | 8 |
| 6i | (-1,-1) (-1,1) (1,-1) | `S.S/.S./SSS` | 4 | lr,1 | 2 (2) | 9 | 2 | 8 |
| 6j | (-1,0) (0,-1) (0,0) | `SSS/S.S/.S.` | 4 | lr,1 | 2 (2) | 9 | 2 | 8 |
| 6k | (-1,0) (0,0) (1,0) | `.SS/S.S/SS.` | 2 | r180,atr,tr,1 | 8 (4) | 9 | 2 | 8 |
| 6l | (-1,-1) (-1,1) (0,0) | `S.S/..S/SSS` | 4 | tr,1 | 2 (2) | 12 | 1 | 4 |
| 6m | (-1,-1) (-1,1) (1,0) | `..S/.SS/SSS` | 4 | tr,1 | 2 (2) | 12 | 1 | 4 |
| 6n | (-1,-1) (0,0) (0,1) | `S../S.S/SSS` | 8 | 1 | 1 (1) | 12 | 1 | 4 |
| 6o | (-1,-1) (0,1) (1,0) | `.../SSS/SSS` | 4 | lr,1 | 6 (2) | 12 | 1 | 4 |
| 6p | (-1,-1) (0,0) (1,1) | `S.S/S.S/S.S` | 2 | r180,ud,lr,1 | 12 (12) | 15 | 0 | 0 |
| 7a | (-1,0) (1,0) | `.SS/SSS/SS.` | 2 | r180,atr,tr,1 | 4 (4) | 6 | 5 | 40 |
| **7b** (Bremner) | (-1,-1) (-1,0) | `S.S/SSS/SS.` | 8 | 1 | 1 (1) | 9 | 4 | 32 |
| 7c | (-1,0) (0,-1) | `SSS/SSS/.S.` | 4 | lr,1 | 6 (2) | 9 | 4 | 32 |
| 7d | (-1,-1) (-1,1) | `S.S/.SS/SSS` | 4 | tr,1 | 2 (2) | 12 | 3 | 24 |
| 7e | (-1,-1) (0,1) | `S../SSS/SSS` | 8 | 1 | 1 (1) | 12 | 3 | 24 |
| 7f | (-1,-1) (1,1) | `S.S/SSS/S.S` | 2 | r180,ud,lr,1 | 12 (12) | 12 | 3 | 24 |
| 7g | (-1,0) (0,0) | `SSS/S.S/SS.` | 4 | tr,1 | 2 (2) | 12 | 3 | 24 |
| 7h | (-1,-1) (0,0) | `S.S/S.S/SSS` | 4 | lr,1 | 2 (2) | 15 | 2 | 16 |
| 8a | (-1,0) | `SSS/SSS/SS.` | 4 | tr,1 | 2 (2) | 10 | 6 | 96 |
| 8b | (-1,-1) | `S.S/SSS/SSS` | 4 | lr,1 | 2 (2) | 13 | 5 | 80 |
| 8c | (0,0) | `SSS/S.S/SSS` | 1 | D4 | 8 (8) | 16 | 4 | 64 |
| 9a | — | `SSS/SSS/SSS` | 1 | D4 | 8 (8) | 12 | 8 | 256 |

Bremner's square (m : S : D) = (180625 : −41496 : 138600) has non-square cells (−1, 0) and (−1, 1), an
element of the orbit `7b` (eight board images). `7b` and `7e` are the two seven-square configurations
with trivial stabiliser and trivial Aut(arr).

**Proposition 2.2 (isomorphisms and automorphisms, k ≥ 7)** *(written proof, independently refereed)*.

- (a) X_A ≅ X_A' over a field F ⊇ Q exactly when there is a projective map g with l_{σ(c)} ∘ g = ν_c l_c
  for a bijection σ: A → A' and all ν_c in one square class of F*.
- (b) Over Q̄, Aut(X̃_A) is an extension of Aut(arr A) by G = (Z/2)^{k−1}. So |Aut| over Q̄ is 64·|Aut(arr)|
  for k = 7, which gives 256, 64, 384, 128, 64, 768, 128, 128 for `7a`…`7h`.

*Proof.*
1. X̃_A is minimal of general type. An isomorphism therefore induces an isomorphism of canonical models
   X_A → X_A' preserving K = O(k − 6).
2. Pic X̃_A is torsion-free, since π₁ = 1 (§4), and H = O(1) is a root of K. So the isomorphism preserves
   O(1) and is linear, because complete intersections are linearly normal.
3. It then maps the (k−3)-dimensional web of quadrics through X_A to that of X_A'.
4. The singular members of the web are the hyperplanes {r_c = 0}. A general member of {r_c = 0} has
   rank k − 1 and kernel ⟨e_c⟩.
5. The linear map therefore permutes the coordinate axes, i.e. it is monomial: x_c ↦ δ_c x_{σ(c)}.
6. Preserving the webs then means exactly that the line vectors match up to ν_c = δ_c^{±2}.

Diagonal maps with σ = id are the sign changes, which gives (b). ∎

**Coincidences** (`configurations.json`, key `coincidences`; exact search over all frame maps):

| equivalent sub-arrangements | over Q? |
|---|---|
| `6a` ≅ `6c` | no: ratios in classes {1, −2}, so isomorphic over Q(√−2) |
| `6d` ≅ `6k` | yes |
| `6f` ≅ `6j` | no: over Q(√−2) |
| `6h` ≅ `6i` | yes |

For k = 7, 8 no two orbits are equivalent, so by Proposition 2.2 the eight seven-square and the three
eight-square surfaces are pairwise non-isomorphic over Q̄.

**Scope for k = 6 (polarised statement).** The four pairs are exhaustive as projective equivalences of
the six-line arrangements. By the argument of Proposition 2.2 they are therefore also exhaustive as
isomorphisms of the K3 surfaces that preserve the hyperplane class H, the "polarised" isomorphisms.
The field `isomorphic_over_Q` in `configurations.json` is a polarised statement.

For abstract isomorphisms of K3 surfaces, which need not preserve H since K = 0, exhaustiveness is
**not proved**. Different Picard numbers separate types, so an unpolarised isomorphism could only occur
within one of these groups:
- ρ = 20: {6a, 6c, 6d, 6k, 6o, 6p};
- ρ = 19: {6b, 6f, 6h, 6i, 6j, 6l, 6m};
- ρ = 18: {6e, 6g, 6n}.

These ranks are from Auel–Singer's Table 2; we prove only some of them (§6.2). Closing the gap needs
transcendental-lattice or Frobenius comparisons within each group.

Isogeny-like relations show up only through shared K3 pieces of H² (§6.1):
- `7a`, `7b` and `7c` contain a `6a`/`6c` piece, the K3 shared with the cuboid surface (§10);
- `7f` and `7h` contain the Kummer piece `6p`;
- `7d`, `7e` and `7g` contain neither.

## 3. Singularities

**Proposition 3.1** *(written proof, independently refereed).*
- X_A is a reduced, irreducible, normal complete intersection of dimension 2 and degree 2^{k−3}.
- Sing X_A is the set of points over the triple points of A: 2^{k−4} points over each, each an ordinary
  double point (A₁).
- Over a double point of A the cover is smooth.

*Proof.*
1. Let J = R·diag(2x), where R is the relation matrix. Write Z = {c : x_c ≠ 0}; then rank J = rank R_Z,
   the columns of R indexed by Z. Gale duality gives
   rank R_Z = k − 3 − (|A∖Z| − rank V_{A∖Z}), where V_{A∖Z} is the 3 × |A∖Z| matrix of line vectors.
2. So x is singular exactly when the lines of A∖Z, all of which pass through π(x), are linearly
   dependent. Since no four cell lines are concurrent, this happens exactly when π(x) is a triple point
   of A and Z = A ∖ {its three lines}.
3. At such a point the three lines satisfy l_a − 2l_b + l_c = 0: every grid triple is an arithmetic
   progression of cells. Locally the surface is x_a² + x_c² = 2x_b², with the other coordinates units.
   That is a quadric cone, an A₁ point.
4. The number of points over the triple point is 2^{k−3}/2, the choices of sign of the remaining
   coordinates up to ±1.
5. Over a double point, (u, v) ↦ (u², v²) is smooth.
6. Normality follows from isolated singularities on a complete intersection (Serre's criterion).
   Irreducibility follows because the classes of l_c/l_{c₀} are independent modulo squares.
∎

Check: brute-force enumeration of P^{k−1}(F_p) finds exactly the predicted F_p-rational nodes, using
the Jacobian criterion on every F_p-point of X_A. The primes were p = 5, 7, 11 for k = 7, p = 5, 7 for
k = 8, and p = 5 for k = 9 (`pointcounts.py`).

## 4. Invariants of the minimal resolution

Writing f₀ = t₂ + t₃, f₁ = 2t₂ + 3t₃ and ℓ = 2^{k−4} t₃ for the number of nodes:

| k | K² | c₂ | χ(O) | p_g | q | h^{1,1} | b₂ | signature | c₁² − c₂ | e(singular X_A) | κ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 0 | 24 | 2 | 1 | 0 | 20 | 22 | −16 | −24 | 24 − ℓ | 0 (K3) |
| 7 | 16 | 80 | 8 | 7 | 0 | 64 | 78 | −48 | −64 | 80 − ℓ | 2 |
| 8 | 128 | 256 | 32 | 31 | 0 | 192 | 254 | −128 | −128 | 256 − ℓ | 2 |
| 9 | 576 | 768 | 112 | 111 | 0 | 544 | 766 | −320 | −192 | 768 − ℓ | 2 |

Per configuration the only varying numbers are t₂, t₃ and ℓ (table in §2). The full per-configuration
table is `invariants_table.md` and `invariants.json`. Status: *written proof, independently refereed; all three
methods and point counts agree exactly.*

**Method H (Hirzebruch).** The (Z/2)^{k−1} Kummer cover Y of P̂ branched along the strict transforms
L̂_c and the exceptional lines E_p (for triple points p) is X̃_A. Over E_p the cover consists of
2^{k−4} disjoint smooth rational curves of self-intersection −2:
- each component is a (Z/2)²-cover of P¹ branched in 3 points, so g = 0;
- 4·2^{k−4}·C² = 2^{k−1}·E_p² gives C² = −2.

Then:
- e is additive over the strata (complement, open lines, double points, exceptional curves).
- K_Y = π*(K_P̂ + ½ Σ L̂_c + ½ Σ E_p) = π*((k/2 − 3)H), because the E_p coefficient 1 − 3/2 + 1/2
  vanishes. This gives K² = 2^{k−1}(k/2 − 3)² = 2^{k−3}(k − 6)².
- Both agree with Hirzebruch's closed formulas for exponent n = 2 (Hirzebruch 1983):
  - c₂ = n^{k−3}(n²(3 − 2k + f₁ − f₀) + 2n(k − f₁ + f₀) + f₁ − t₂),
  - c₁² = n^{k−3}(n²(−5k + 9 + 3f₁ − 4f₀) + 4n(k − f₁ + f₀) + k + t₂ + f₁ − f₀).
- Substituting t₂ + 3t₃ = k(k−1)/2 gives c₂ = 2^{k−4}(k² − 9k + 24), independent of A.

**Method P (Pardini).**
- π_*O_X = ⊕_I L_I^{−1} with L_I = O(|I|/2) over the even subsets I ⊆ A, because 2L_I = Σ_{c∈I} l_c
  (Pardini 1991).
- This gives χ(O) = Σ_j C(k, 2j)(j−1)(j−2)/2 and p_g = Σ_j C(k, 2j)·C(j−1, 2), with h²(O(−j)) = h⁰(O(j − 3)).
- q = 0 because h¹(P², O(d)) = 0. The singularities are rational, so these values hold for X̃_A.
- With K² from K = π*((k/2 − 3)H), Noether's formula gives c₂.

**Method C (complete intersection).**
- χ(O) is the value at 0 of the Hilbert polynomial Σ_j (−1)^j C(k−3, j) C(t − 2j + k − 1, k − 1).
- e of the smooth complete intersection of type (2^{k−3}) is 2^{k−3}·[h²](1+h)^k(1+2h)^{−(k−3)}.
- e(X̃_A) equals the smooth value, since both a node's resolution and its smoothing add 1 to e(X_A).

**Point counts** (`pointcounts.py`, exact, all assertions pass):

1. #X_A(F_p) by brute force on the quadrics equals the fibre formula
   Σ_P ½[Π(1 + χ(l_c(P))) + Π(1 − χ(l_c(P)))].
2. The singular F_p-points equal the predicted rational nodes.
3. e(X̃_A) recomputed from point counts gives 80, 256, 768. Each stratum of P² has a quadratic
   point-count polynomial, fitted at p = 5, 7, 11 and checked at 13, 17; its value at q = 1 is the
   stratum's Euler number (Katz). The geometric fibre sizes were counted by brute force over F_{p²}.
4. a_p = #X̃_A(F_p) − 1 − p² satisfies |a_p| ≤ b₂ p for all p ≤ 97.
5. At p = 73 and p = 97 (≡ 1 mod 24), the Frobenius trace on every χ_I-piece of H² with |I| ≤ 4 equals
   p·h_I exactly (§6). This independently confirms the piece dimensions and that those pieces are
   algebraic.

**Further properties** *(written proof, independently refereed, standard ingredients)*:

- **Minimal, canonical model.** K_X̃ = σ*O(k − 6) is nef, so X̃_A is minimal, of general type for k ≥ 7.
  K_{X_A} = O_{X_A}(k − 6) is ample for k ≥ 7, so X_A is the canonical model.
- **π₁ = 1.**
  - A nodal complete intersection is homotopy equivalent to the smooth one with the vanishing 2-spheres
    coned off, so it is simply connected.
  - Coning off a node and resolving it both attach a simply connected piece, so π₁(X̃_A) = π₁(X_A) = 1.
  - Hence Pic X̃_A = NS X̃_A is torsion-free.
- **H is primitive.** By Brieskorn–Tyurina simultaneous resolution, X̃_A is diffeomorphic to the smooth
  complete intersection, with H = σ*O(1) corresponding to the hyperplane class h. By Lefschetz, h is
  primitive in H²(Z) (some 2-cycle has degree 1). So H ∉ 2 Pic X̃_A; this is used in §8.

## 5. Canonical and bicanonical maps

*(written proof, independently refereed; dimensions checked exactly by `canonical.py`)*

- The ideal of X_A has the complete-intersection Hilbert function in degrees 1–3.
- A complete intersection is projectively normal, so H⁰(O_X(d)) = (R/I)_d.
- The checks give p_g = 7, 31, 111 and P₂ = χ + K² = 24, 160, 688.

**k = 7.** K_{X_A} = O_{X_A}(1), so the canonical map of X̃_A is σ followed by the inclusion
X_A ⊂ P⁶. It is base-point free and birational onto its image. The image is the canonical model, a
nodal complete intersection of four quadrics of degree K² = 16.

An explicit basis of H⁰(K) is ω_c = π*Ω₀ / Π_{d≠c} x_d, c ∈ A, where Ω₀ = m dS∧dD − S dm∧dD + D dm∧dS:
- the weights match: 6 in x;
- π*Ω₀ vanishes to order 1 along each ramification curve x_d = 0, so ω_c is regular, with divisor
  exactly {x_c = 0};
- hence ω_c corresponds to x_c under K ≅ O(1).

G acts on ω_c by the character ε ↦ Π_{d≠c} ε_d, i.e. χ_{A∖{c}}. So H⁰(K) is the sum of the seven
one-dimensional eigenspaces for the characters of the six-element subsets I = A ∖ {c}, in agreement
with Pardini: h⁰(K_P² + L_I) = h⁰(O(|I|/2 − 3)) = 1 iff |I| = 6.

The bicanonical map is the restriction of the quadratic Veronese map, an embedding X_A → P²³ of degree 64.

**k = 8.** K = O(2), and |K| is the restriction of |O_{P⁷}(2)| (31 = 36 − 5): an embedding of degree 128.
Eigenspaces:
- x_c x_d (c ≠ d): character χ_{A∖{c,d}}, 28 one-dimensional spaces;
- span{x_c²} modulo the 5 relations: character χ_A, 3-dimensional (= π*H⁰(O_P²(1))).

**k = 9.** K = O(3), 111 = 84 + 9·3:
- x_c x_d x_e: character χ_{A∖{c,d,e}};
- x_c·π*H⁰(O(1)): character χ_{A∖{c}}.

## 6. The eigen-decomposition of H² and Picard numbers

> **Superseded where this section gives bounds.** The exact values are now known:
> - the sixteen six-line K3 types have ρ = 20, 19, 18 as in §6.2's "evidence" column;
> - the seven-square surfaces `7a`–`7h` have ρ = 60, 57, 61, 56, 56, 58, 54, 54;
>
> both refereed in `reviews/picard-k3/REPORT.md`.
> - the nine-square surface has ρ = 426 (two independent proofs: `nine/picard/REPORT.md` and
>   `surfaces/picard/NINE.md`);
> - the eight-square surfaces `8a`–`8c` have ρ = 164, 157, 150.
>
> The decomposition of §6.1 and the bound ρ ≤ 496 of §6.4 are refereed
> (`reviews/picard-conflict/REPORT.md`). The rest of this section is kept as the original derivation.

### 6.1 Pieces

H²(X̃_A, Q) = ⊕_χ H²_χ over the characters χ_I of G (I ⊆ A even).

- **Trivial piece:** H²(P̂), of dimension 1 + t₃.
- **Piece for I ≠ ∅:** the anti-invariant part of the double cover Y_I = X̃_A/ker χ_I → P̂. Y_I is
  branched along the strict transforms of the lines of I and the E_p with |I ∩ p| odd. Its dimension is
  h_I = e(P̂) − e(B_I).
  - Check: the h_I add up to b₂ in every case (`invariants.py`).
  - The Frobenius trace on the piece is Σ_{y∈P̂(F_q)} χ_q(f_I(y)) (`pointcounts.piece_traces`).
- **|I| ≤ 4.** The piece has no (2,0)-part, since p_g of the piece is h⁰(O(|I|/2 − 3)) = 0. So it is
  entirely algebraic (Lefschetz (1,1)), and its trace is p·h_I when all classes are rational. Both
  points were confirmed at p = 73 and 97.
- **|I| = 6.** Y_I is birational to the K3 double plane K3_I: w² = Π_{c∈I} l_c. The transcendental
  lattice is a birational invariant and T(X̃)^{ker χ_I} = T(Y_I), so rank T(X̃_A)_{χ_I} = T(K3_I) := 22 − ρ(K3_I).
- **|I| = 8.** The piece is the double plane branched along eight lines, with p_g = 3: 6 ≤ T ≤ 15 − t₃(I).

Hence *(written proof, unrefereed)*:

  ρ(X̃_A) = b₂ − Σ_{|I|=6} T(K3_I) − Σ_{|I|=8} T(Oct_I).

For k = 6 this says ρ(X_B) = ρ(K3_B): the six-square K3 surface and the six-line double plane have
the same Picard number.

The six-line K3 surfaces depend only on the type of I among `6a`…`6p`. Their multiplicities in each
X_A are in `k3pieces.json` (`composition`):

| surface | six-line pieces |
|---|---|
| 7a | 6b, 6b, 6b, 6b, 6c, 6c, 6k |
| 7b | 6a, 6b, 6d, 6e, 6f, 6g, 6h |
| 7c | 6a, 6c, 6c, 6f, 6f, 6j, 6o |
| 7d | 6d, 6g, 6g, 6i, 6i, 6l, 6m |
| 7e | 6b, 6f, 6g, 6h, 6m, 6n, 6o |
| 7f | 6h, 6h, 6h, 6h, 6i, 6i, 6p |
| 7g | 6e, 6e, 6j, 6j, 6k, 6n, 6n |
| 7h | 6e, 6e, 6l, 6l, 6n, 6n, 6p |

### 6.2 Picard numbers of the sixteen six-line K3 surfaces

**Lower bound.** ρ(K3_B) ≥ 16 + t₃(B): the pull-back of a line together with the exceptional curves,
1 + (15 − 3t₃) A₁ curves and 4t₃ D₄ curves.

**Upper bound (`k3pieces.py`).** We count S_B(q) = Σ_{P∈P²(F_q)} χ_q(Π_B l_c(P)), which is the
Frobenius trace on the (6 − t₃)-dimensional anti-invariant part:
- for p = 5, 7, 11, 13 we use q = p, p², p³;
- for p = 17, …, 47 we use q = p, p² (enough by the functional equation when t₃ ≥ 1).

Each characteristic polynomial and its roots of unity give ρ(K3_B ⊗ F̄_p) = 16 + t₃ + #(roots of
unity). By specialisation this bounds ρ over Q̄.

Independent check: Sage's own finite fields reproduce the S-values for `6e` (p = 5), `6g` (p = 11)
and `6n` (p = 7) exactly (`k3check.sage`).

| type | t₃ | 16 + t₃ | ρ(F̄_p) observed (p = 5 … 47) | supersingular primes | status of ρ(K3_B) over Q̄ |
|---|---|---|---|---|---|
| 6a, 6c | 3 | 19 | 20 or 22 | 5,7,13,23,29,31,37,47 = inert in Q(√−2) | **20** (Stoll–Testa transfer, §10); CM by Q(√−2) |
| 6b | 3 | 19 | 20 (22 at 31) | 31 | 19 or 20; evidence 19 |
| 6d, 6k | 2 | 18 | 20 or 22 | p ≡ 3 mod 4 | 18…20; evidence 20 (CM by Q(i)) |
| 6e | 2 | 18 | **18** at p = 5, 19, 23, 29, 43 | — | **18 (proven)** |
| 6f, 6j | 2 | 18 | 20 (22 at 41, 47) | 41, 47 | 18…20; evidence 19 |
| 6g | 2 | 18 | **18** at p = 11, 13, 37 | — | **18 (proven)** |
| 6h, 6i | 2 | 18 | 20 (22 at 17) | 17 | 18…20; evidence 19 |
| 6l | 1 | 17 | 20 (22 at 17) | 17 | 17…20; evidence 19 |
| 6m | 1 | 17 | 20 (22 at 41, 47) | 41, 47 | 17…20; evidence 19 |
| 6n | 1 | 17 | **18** at p = 7, 31 | — | **17 or 18 (proven)**; evidence 18 |
| 6o | 1 | 17 | 20 or 22 | 13,17,19,23,37,41,43,47 = inert in Q(√−6) | 17…20; evidence 20 (CM by Q(√−6)) |
| 6p | 0 | 16 | 20 or 22 | 5, 11 (≡ 2 mod 3) | **20**: Kummer surface, see below |

**`6p` is a Kummer surface** *(written proof, unrefereed)*.
- Its six lines are dual to the points (±1,0), (0,±1), ±(1,−1) of the conic i² + ij + j² = x². So they
  are tangent to one conic, and the double plane is the Kummer surface of J(C), where C is the double
  cover of the conic branched at the six tangency points (classical; Dolgachev, *Classical Algebraic
  Geometry*, §10.3).
- The map (i, j) ↦ (−j, i + j) has order 6 and permutes the six points cyclically, so C ≅ {y² = x⁶ − 1}.
- J(C) is isogenous to E₀² with E₀: y² = x³ − 1, which has CM by Z[ζ₃]. So ρ(J) = 4 and ρ(Km) = 20.
- This agrees with supersingular reduction exactly at the tested primes ≡ 2 mod 3.

**Agreement with Auel–Singer, Table 2.** Their geometric Picard ranks of the six-square K3 surfaces
are proved by van Luijk's method, using Bremner's orbit labels, which we have not matched one by one.
Grouped by node count (4t₃), they are:

| node count | t₃ | their ranks |
|---|---|---|
| 12 | 3 | 20, 20, 19 |
| 8 | 2 | 20 (pair), 19 (pair), 19, 19, 18, 18 |
| 4 | 1 | 19, 20, 18, 19 |
| 0 | 0 | 20 |

These multisets are exactly the values above (proven or "evidence"), including both isomorphic pairs.
Their ranks are the natural candidates to close our open cases. *(Consistency check of two independent
computations, not a proof of the open cases here.)*

### 6.3 Picard numbers of X̃_A

`picard.py` combines §6.1 and §6.2:

| surface | b₂ | h^{1,1} | proven interval for ρ | ρ if the "evidence" ranks hold |
|---|---|---|---|---|
| 7a | 78 | 64 | 58 … 64 | 60 |
| 7b | 78 | 64 | 53 … 60 | 57 |
| 7c | 78 | 64 | 55 … 64 | 61 |
| 7d | 78 | 64 | 48 … 60 | 56 |
| 7e | 78 | 64 | 48 … 60 | 56 |
| 7f | 78 | 64 | 52 … 64 | 58 |
| 7g | 78 | 64 | 48 … 56 | 54 |
| 7h | 78 | 64 | 48 … 56 | 54 |
| 8a | 254 | 192 | 142 … 180 | ≤ 167 |
| 8b | 254 | 192 | 131 … 176 | ≤ 161 |
| 8c | 254 | 192 | 123 … 160 | ≤ 152 |
| 9a | 766 | 544 | 351 … 496 | ≤ 456 |

*Status: the intervals are computer algebra (exact) + written proof, unrefereed. The last column is
conditional on the six-line ranks marked "evidence".*

For k = 8, 9 the lower ends of the intervals are crude: they use T(Oct) ≤ 15 − t₃.

In particular, `7b` (Bremner's surface), `7d`, `7e`, `7g` and `7h` do **not** have maximal Picard number.
So the Stoll–Testa approach (Picard lattice equal to H^{1,1}, then enumerating classes of small degree)
does not carry over verbatim to them. For `7a`, `7c` and `7f`, maximality holds iff the K3 pieces `6b`,
`6k`, `6f`, `6j`, `6o`, `6h`, `6i` are all singular; the evidence says they are not, except `6k` and `6o`.

### 6.4 Conflict with Auel–Singer, Theorem 3

Auel–Singer (arXiv:2609.09351v1, Theorem 3 and §5) state 518 ≤ ρ(Ṽ) ≤ 544 for the nine-square surface.
They obtain the lower bound as the rank of a 1204 × 1204 intersection matrix of explicit curves.

By §6.1, ρ(Ṽ) = 766 − Σ_{84 six-subsets} T(K3_I) − Σ_{9 eight-subsets} T(Oct_I), with T(Oct) ≥ 6 and
T(K3) ≥ 2. The 84 six-subsets consist of 8 of type `6e`, 8 of type `6g` and 8 of type `6n`, plus 60
others. Our proven values T(6e) = T(6g) = 4 and T(6n) ≥ 4 then give

  ρ(Ṽ) ≤ 766 − (84·2 + 24·2) − 9·6 = **496 < 518**.

With the ranks of Auel–Singer's own Table 2 the bound becomes ρ(Ṽ) ≤ 456. Their Remark 5.2 expects
ρ = 544. That would need every one of the 84 K3 pieces to be singular, which their Table 2 excludes.

The decomposition uses only standard facts:
- H²(X/H) = H²(X)^H for a finite group action H;
- the transcendental lattice is a birational invariant;
- p_g = 1 for each six-line piece and p_g = 3 for each eight-line piece, so those pieces carry
  non-algebraic classes;
- the six-square K3 surface is the quotient of Ṽ by the sign changes of the three released
  coordinates (Auel–Singer's "coordinate projection").

Where we think the error lies (untested hypothesis): their intersection numbers C̃·D̃ = #(C ∩ D) − #(C ∩ D ∩ Sing V).
- In a resolution of an A₁ point, two strict transforms through the node still meet on the exceptional
  conic when they have the same tangent ruling.
- Two components of one hyperplane section through a node typically do.
- An error of this kind changes the matrix and can raise its rank.

**This needs an independent referee before anyone relies on either number.** Status:
*computer algebra + written proof, unrefereed.*

## 7. Curves over lines

**Proposition 7.1** *(written proof, independently refereed)*. Let L ⊂ P² be a line and n the number of
distinct points in which L meets the lines of A other than L. Consider the reduced irreducible curves
C ⊂ X̃_A that dominate L. Then:

- They are smooth and isomorphic, permuted transitively by G.
- Their number is 2^{k−n} if L ∉ A and 2^{k−1−n} if L ∈ A (the branch case).
- Each C is a (Z/2)^{n−1}-cover of P¹ branched in n points with ramification index 2, so
  g(C) = 1 + 2^{n−3}(n − 4).
- K·C = (k/2 − 3)·2^{n−1}, C² = 2^{n−2}(n − k + 2), and deg C ⊂ P^{k−1} = 2^{n−2}.
- C meets the exceptional curves over the triple points of A on L transversally. The two branches
  through a point over a double point of A on L belong to different components.

Two cautions:
- **The components are not disjoint in general.** The two components through a point over a double
  point of A on L meet there, transversally, at a smooth point of the surface. The referee's example is
  `7b`, L = {2m + S + D = 0} through (1 : −1 : −1), where locally x_{(1,0)}² + x_{(0,1)}² = 0.
- **The total preimage contains more.** Over a triple point of A on L, the total preimage of L in X̃_A
  also contains exceptional curves.

Self-intersections refer to the individual components.

*Proof.*
1. On L the forms l_c (c ∈ A) restrict to linear forms. Forms vanishing at the same point of L are
   proportional, so the restricted Kummer extension has rank n − 1.
2. Through a double point of A on L the two branches of the preimage are exchanged by e_c, which fixes
   the point. e_c does not stabilise a component, because χ_{{c,d}} is trivial on it. So each component
   is smooth there, and two different components cross there.
3. At a triple point p ∈ L the strict transform meets the branch curve E_p once, so the component is
   smooth there.
4. Riemann–Hurwitz gives g. The canonical degree comes from K = σ*π*((k/2 − 3)H). Adjunction then
   gives C² (p_a = g by smoothness).
∎

These match the curves known for the nine-square surface:
- the 128 conics over S = 0 and D = 0, with n = 3, g = 0, C² = −8 (Carlson's 128 conics);
- the 16 genus-1 curves over m = 0, with n = 4, C² = −12 (Auel–Singer, Prop. 3.3).

**Lines that can lift to genus ≤ 1.** g ≤ 1 iff n ≤ 4, i.e. Σ_{P∈L} (r_P(A) − 1) ≥ k − 4, where r_P(A)
is the number of lines of A through P. For k ≥ 7 a non-branch line therefore needs at least two of the
20 multiple points of the full arrangement; a branch line is a cell line.

The lines through two multiple points form a finite list of **69 candidate lines** (`lines.json`); it
contains all eight coincidence lines:
- 9 cell lines;
- the 8 coincidence lines S = 0, D = 0, S = ±D, S = ±2D, 2S = ±D;
- 52 further lines such as 2m + S = 0 and 3m + S + D = 0.

Not every candidate is eligible. Testing every configuration with 7, 8 or 9 cells (confirmed by the
referee's independent census):

| squares required | lines with a lift of genus ≤ 1 for some configuration | of these, outside the 17 degeneracy lines |
|---|---|---|
| 7 | 41 | 28 |
| 8 | 17 | 8 |
| 9 | 3 (S = 0, D = 0, m = 0) | 0 |

The other candidates have lifts of genus ≥ 5 on every configuration of that size.

**Genus ≤ 1 curves over lines on the seven- and eight-square surfaces.** Numbers of curves (components)
over the special lines; "degenerate" as in §9.

| config | g=0 degenerate | g=1 degenerate | g=0 non-degenerate | g=1 non-degenerate | non-degenerate lines (genus; square classes of the ratios κ) |
|---|---|---|---|---|---|
| 7a | 40 | 24 | 0 | 32 | `3m-S-D` (g=1; -2); `3m-S+D` (g=1; -2); `3m+S-D` (g=1; -2,1); `3m+S+D` (g=1; -2,1) |
| 7b | 32 | 28 | 0 | 56 | `m+S-3D` (g=1; 2,6); `m+2S+D` (g=1; 2,3,6); `2m+D` (g=1; -3,-1,3); `2m+S-D` (g=1; -3,-1,3); `2m+S` (g=1; -1); `3m+S-D` (g=1; -2,1); `3m+S+D` (g=1; -2) |
| 7c | 40 | 20 | 16 | 40 | `m+S+3D` (g=1; 2,3); `m+3S+D` (g=1; 2,3); `2m+S+D` (g=1; -3,-1,3); `3m-S+D` (g=1; -2); `3m+S-D` (g=1; -2,1); `3m+S+D` (g=0; -2,1) |
| 7d | 32 | 24 | 16 | 32 | `m+S-2D` (g=1; 2,3); `m+S+2D` (g=1; 2,3,6); `2m-D` (g=1; -3,-1); `2m+D` (g=1; -3,-1,3); `2m+S` (g=0; -3,-1,3) |
| 7e | 32 | 28 | 0 | 72 | `m+S-3D` (g=1; 2,6); `m+S-2D` (g=1; 2,3); `2m-S` (g=1; -3,-1); `2m+D` (g=1; -1,3); `2m+S-D` (g=1; -3,-1,3); `2m+S` (g=1; -3,-1,3); `3m-S-D` (g=1; -2,1); `3m-S+D` (g=1; -2); `3m+S-D` (g=1; -2,1) |
| 7f | 56 | 0 | 0 | 48 | `2m-S` (g=1; -3,-1); `2m-S+D` (g=1; -3,-1); `2m-D` (g=1; -3,-1); `2m+D` (g=1; -3,-1,3); `2m+S-D` (g=1; -3,-1,3); `2m+S` (g=1; -3,-1,3) |
| 7g | 32 | 16 | 0 | 64 | `m+S-3D` (g=1; 2,6); `m+S+3D` (g=1; 2,3); `m+2S-D` (g=1; 2,3,6); `m+2S+D` (g=1; 2,3,6); `m+3S-D` (g=1; 2,3); `m+3S+D` (g=1; 2,3); `3m+S-D` (g=1; -2); `3m+S+D` (g=1; -2) |
| 7h | 32 | 20 | 0 | 64 | `m-3S+D` (g=1; 2,6); `m-2S+D` (g=1; 2,3); `m+S-3D` (g=1; 2,6); `m+S-2D` (g=1; 2,3); `m+S+2D` (g=1; 2,3,6); `m+2S+D` (g=1; 2,3,6); `2m+D` (g=1; -3,-1); `2m+S` (g=1; -3,-1) |
| 8a | 64 | 24 | 0 | 32 | `3m+S-D` (g=1; -2,1); `3m+S+D` (g=1; -2,1) |
| 8b | 64 | 24 | 0 | 32 | `2m+D` (g=1; -3,-1,3); `2m+S` (g=1; -3,-1,3) |
| 8c | 64 | 16 | 0 | 0 | none |
| 9a | 128 | 16 | 0 | 0 | none |

Here κ = l_c/l_d|_L for two lines c, d of A meeting L in the same point; it is constant on L. A
rational point over L with x_c x_d ≠ 0 forces κ ∈ Q*². For example, on 2m + S = 0 one has
l_{(0,0)} = −l_{(1,0)}, so two entries are negatives of each other.

In `lines.json` the field `rational_points_possible` means only "all constant ratios on L are squares".
That is a necessary condition, not a statement that rational points exist. The name is kept because the
referee's audit reads it.

**Theorem 7.2** *(written proof, independently refereed + exact computation; uses Faltings)*. Let
|A| ≥ 7 and let L be a line of P² that is not one of the 17 degeneracy lines of §9. Then L(Q) contains
only finitely many points P such that, after a common scaling, l_c(P) is a nonzero rational square for
every c ∈ A.

*Proof.* Split by the number n of Proposition 7.1.
- **n ≥ 5.** Every component over L has genus 1 + 2^{n−3}(n − 4) ≥ 5, is defined over a number field,
  and has finitely many points over that field (Faltings). This covers every line with n ≥ 5, special
  or not. Example: m − 3S − 2D = 0 is a candidate line outside Δ, but on `7a` it has n = 7, g = 49 and
  no proportional pair.
- **n ≤ 4.** L is one of the eligible candidate lines. The census shows a ratio κ of square class ≠ 1
  for every non-degenerate such pair (A, L); there are 57 pairs among the named configurations, 53 for
  seven squares and 4 for eight. A rational point would then need x_c x_d = 0, so it lies over the
  finitely many points of L where l_c l_d vanishes.
- **Lines defined only over an extension.** These contain at most one rational point.
∎

So no line of the plane carries an infinite family of non-degenerate seven-square magic squares. Single
isolated boards on lines of high genus are not excluded. A construction of a family has to use curves
of plane degree ≥ 2.

We make no novelty claim. The statement is elementary once Proposition 7.1 is in place, and we did not
search specifically for it.

*Credit.* Theorem 7.2 generalises item A2 of `prior/squares/REPORT.md` (lines through Bremner's point,
`prior/squares/lines-through-bremner.md`), from the owner's earlier squares attack. That item treats the
pencil of lines through P₀ = (180625 : −41496 : 138600) on the surface `7b` and finds genus ≥ 5 there.
Theorem 7.2 covers every line on every configuration with |A| ≥ 7.

**Other known curves.**
- The 2^{k−4}·t₃ exceptional (−2)-curves.
- The lines above give, for k = 6, many elliptic fibrations: the pencil of lines through a triple point
  has n = 4. Fibrations are left to the quotients/fibrations track.
- Through a triple point, for k = 7, the pencil gives a fibration in curves of genus 5 (n = 5, C² = 0).
- Through a double point it gives genus 17 (n = 6, C² = 16).

## 8. Which finiteness theorems apply

*(written proof, independently refereed with the corrections below; every cited theorem is published)*

Thresholds below are for ℓ = number of nodes. Δ = 3c₂ − c₁², and c₂^orb = c₂(X̃) − (3/2)ℓ is the orbifold
Euler number.

| name | nodes | Miyaoka max nodes | BTVA ℓ_min | RR14 min | BDO (corr.) min | c₂^orb | K² − c₂^orb | 2(c₁²−c₂)+3ℓ/2 | BTVA | RR14 | best even double cover: branch nodes, K², c₂, c₁²−c₂ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 7a | 40 | 49 | 73 | 86 | 105 | 20 | −4 | −68 | no | no | 32, 32, 64, −32 |
| 7b | 32 | 49 | 73 | 86 | 105 | 32 | −16 | −80 | no | no | 32, 32, 64, −32 |
| 7c | 32 | 49 | 73 | 86 | 105 | 32 | −16 | −80 | no | no | 32, 32, 64, −32 |
| 7d | 24 | 49 | 73 | 86 | 105 | 44 | −28 | −92 | no | no | 16, 32, 112, −80 |
| 7e | 24 | 49 | 73 | 86 | 105 | 44 | −28 | −92 | no | no | 16, 32, 112, −80 |
| 7f | 24 | 49 | 73 | 86 | 105 | 44 | −28 | −92 | no | no | 16, 32, 112, −80 |
| 7g | 24 | 49 | 73 | 86 | 105 | 44 | −28 | −92 | no | no | 16, 32, 112, −80 |
| 7h | 16 | 49 | 73 | 86 | 105 | 56 | −40 | −104 | no | no | 16, 32, 112, −80 |
| 8a | 96 | 142 | 145 | 171 | 210 | 112 | 16 | −112 | no | no | 96, 256, 224, **+32** |
| 8b | 80 | 142 | 145 | 171 | 210 | 136 | −8 | −136 | no | no | 64, 256, 320, −64 |
| 8c | 64 | 142 | 145 | 171 | 210 | 160 | −32 | −160 | no | no | 64, 256, 320, −64 |
| 9a | 256 | 384 | 217 | 257 | 315 | 384 | 192 | 0 | **yes** | no (equality) | 256, 1152, 768, **+384** |

The last column optimises only over unions of **full** triple-point fibres of nodes, which are even
sets exactly when the number of fibres is even (see below). Its maximum over arbitrary even sets of
nodes is not established. This does not affect the negative entries for k = 7, `8b` and `8c`: even a
cover branched at **all** nodes fails c₁² > c₂ there.

All criteria below are **sufficient** conditions. Failure means only that the criterion in question
gives no global finiteness result.

**Theorems that do not apply to k = 7, 8:**
- **Bogomolov 1977** (c₁² > c₂ ⇒ curves of bounded genus are bounded) fails for all 28 surfaces.
- **Miyaoka 2008, Theorem 1.1 and Corollary 1.2** (uniform bounds on K·C in terms of the genus alone)
  need K² > c₂ and fail for all 28. Theorem 1.3 and its consequences still bound special classes of
  curves; for example Corollary 1.4 bounds smooth curves when K is nef, even with K² < c₂.
- **Bruin–Thomas–Várilly-Alvarado, §1.4.2/§7** (big cotangent bundle when ℓ > (9/8)(c₂ − c₁²), i.e.
  ℓ_min = 73, 145, 217) applies **only to `9a`**. This is their Theorem 1.5.
- **Roulleau–Rousseau 2014, Theorem 1** needs s₂(Y) + s₂(X_orb) > 0, i.e. ℓ > (4/3)(c₂ − c₁²). It fails
  for all 28, including `9a`, where 256 meets the threshold with equality.
- **Corrected Bogomolov–De Oliveira** needs ℓ > (18/11)(c₂ − c₁²) and fails for all 28.

**The named node-count criteria cannot apply for k = 7, 8 on any nodal complete intersection of these
types.** Miyaoka 1984 (the orbifold BMY inequality c₁² ≤ 3c₂^orb) bounds the number of nodes of a nodal
complete intersection of four quadrics in P⁶ by (2/9)Δ = 49. That is below the BTVA threshold of 73 and
the Roulleau–Rousseau threshold of 86. For five quadrics in P⁷ the bound is 142, below 145 and 171.

This is a statement about these named tests only. Criteria with other local contributions are not
covered here; `PART2.md` §3 treats De Oliveira–Weiss and quotients.

**Lu–Miyaoka 1995, Theorem 1 and Corollary 1 apply to all twelve general-type surfaces.**
- For every curve C of geometric genus g with n_ord ordinary nodes and triple points,
  K·C ≤ Δ + 4g − 4 + n_ord, with Δ = 224, 640, 1728 for k = 7, 8, 9.
- Hence curves of genus ≤ 1 with a bounded number of ordinary singular points are finite in number.
- For curves on X̃_A over a plane curve of degree e covered δ : 1, K·C = (k/2 − 3)eδ.

**Even sets of nodes and double covers** *(written proof, independently refereed)*.
- Every grid triple is an arithmetic progression, so for each triple point p of A,
  div(x_a + i x_c) = 2W_p on X_A. Here W_p is half of the ramification curve over the middle line l_b.
  Pulled back to X̃_A this gives 2W̃_p + Σ_{x over p} E_x + 2(…).
- Hence Σ_{x over p} E_x ≡ H (mod 2 Pic X̃_A).
- H ∉ 2 Pic (§4), so the union of the node sets over a set S of triple points is even iff |S| is even.
  Other even sets may exist; we did not classify them.
- The double cover Z branched exactly at n_b nodes has K_Z² = 2K² and c₂(Z̃) = 2c₂ − 3n_b.
- This gives c₁² > c₂ only for `8a` (S = all 6 triple points, +32) and `9a` (+384, the cover used in the
  repository accompanying Carlson's preprint, as reported).

For **any** finite cover of a seven-square surface étale outside the nodes, c₁² − c₂ = d·(K² − c₂^orb
over the branched nodes) ≤ d·(16 − 80 + 60) < 0. So no such cover, of any degree, satisfies
Bogomolov's inequality. The margin is narrow only for `7a`, at −4 per sheet.

For `8a`: Bogomolov on Z̃ bounds curves of bounded genus on Z̃. A genus ≤ 1 curve C ⊂ X̃ lifts to genus
≤ 1 + (C·ΣE)/2, so we only get finiteness of genus ≤ 1 curves with bounded C·ΣE. That is a variant of
Lu–Miyaoka, not quasi-hyperbolicity.

**Partial BTVA bound on `8a`** (found by the referee; *written proof, unrefereed — needs its own
check*). BTVA's Proposition 3.1, with r counting the exceptional curves removed, gives a lower bound for
symmetric differentials whose coefficient of m³ is (18(K² − c₂) + 16ℓ + 11r)/108. On `8a` this is
(−768 + 11r)/108, positive at r = 70.

Twisting by a smooth hyperplane section costs O(m²). BTVA's Proposition 6.2 then gives finiteness of
the curves of geometric genus ≤ 1 that avoid a chosen set of 70 exceptional curves, and there are
finitely many such choices. So `8a` has only finitely many curves of geometric genus ≤ 1 passing
through at most 26 distinct nodes, with any multiplicities there. For every seven-square surface and
for `8b` and `8c` the coefficient stays negative even at r = ℓ. Details: `reviews/surfaces-invariants/REPORT.md`.

**k = 6.** Every projective K3 surface contains infinitely many rational curves (Chen–Gounelas–Liedtke,
Duke Math. J. 171 (2022)). Our K3s also carry elliptic fibrations (§7). So no finiteness statement holds.

**Status of quasi-hyperbolicity.** It is open for all eleven seven- and eight-square surfaces. It is the
same open question that Stoll–Testa pose for the cuboid surface (their Question 7.5).

## 9. What "degenerate" means

**Definition 9.1.** The *degeneracy locus* Δ ⊂ P² is the union of 17 lines:

- the nine cell lines l_c = 0 (a zero entry);
- the eight coincidence lines {l_c = l_d}, c ≠ d, which are aS + bD = 0 for
  (a, b) ∈ {(1,0), (0,1), (1,1), (1,−1), (1,2), (2,1), (1,−2), (2,−1)}. All pass through (1 : 0 : 0), the
  constant square.

The polynomial

  F_Δ = Π_{c} (m + iS + jD) · S·D·(S+D)(S−D)(S+2D)(S−2D)(2S+D)(2S−D)

has degree 17 and vanishes exactly on Δ.

A curve C ⊂ X̃_A (integral, over Q̄) is **degenerate** if F_Δ ∘ π ∘ σ vanishes identically on C:
either σ contracts C (an exceptional curve; its image is a triple point, which lies on cell lines), or
π(σ(C)) is one of the 17 lines.

**Lemma 9.2** *(written proof, independently refereed; elementary, ready for Lean).* For P = (m : S : D) ∈ P²(Q), the nine
entries m + iS + jD are pairwise distinct and nonzero iff F_Δ(P) ≠ 0.

*Proof.* Entry c is 0 iff l_c(P) = 0. Entries c, d coincide iff (i − i')S + (j − j')D = 0. The vectors
(i − i', j − j') over pairs of cells give exactly the eight directions up to sign and scaling. ∎

**Why all nine cells and not only A.** The primary goal is a magic square in the usual sense, with nine
distinct entries, seven of them squares. A point on a coincidence line {l_c = l_d} with c ∉ A, or with
a zero in a non-square cell, is not such a square. With the smaller locus Δ_A (only lines involving
cells of A), the classification target "all genus ≤ 1 curves are degenerate or listed" would have to
list strictly more curves, and the extra curves are useless for the goal.

`lines.json` records both flags (`degenerate_all_nine`, `degenerate_within_A`). We recommend Δ.

**Positivity is a separate condition.** Δ detects zero and repeated entries only. If the entries must
also be positive, require additionally that the nine values m + iS + jD have a common sign. This is an
open real condition: a semialgebraic region bounded by cell lines, not an algebraic one. Rescaling by a
positive rational square then clears denominators while keeping squares and strict inequalities.

**The boundary curves must be listed too.** A complete geometric classification of curves of genus ≤ 1
on X̃_A consists of two lists:
- the curves inside the boundary: the exceptional curves and the components of genus ≤ 1 over the 17
  lines, given by Proposition 7.1 and the incidence data in `lines.json`;
- the list L_A of curves meeting the open set.

The arithmetic application needs only the second list.

**Arithmetic refinement (optional).** For the finiteness application only curves with infinitely many
rational points matter. A curve over a line L through a point where two lines c, d ∈ A meet, with
κ = l_c/l_d|_L ∉ Q*², has only finitely many rational points (§7). Such curves can be called
*arithmetically inert*. All non-degenerate genus ≤ 1 curves over lines on the seven-, eight- and
nine-square surfaces are inert.

**Classification target, stated checkably.**

> *For each A with |A| ≥ 7, every integral curve of geometric genus ≤ 1 on X̃_A is degenerate (F_Δ
> vanishes on it) or belongs to an explicit finite list L_A of curves, each given by equations over a
> number field.*

The conditional finiteness statement then needs only the members of L_A defined over Q with infinitely
many rational points.

## 10. Relation to the cuboid surface (Stoll–Testa)

*(exact computation `cuboid.py` + written proof, unrefereed)*

The perfect-cuboid surface S of Stoll–Testa (arXiv:1009.0388) is the same construction for the
non-Fano arrangement a, b, c, a+b, b+c, c+a, a+b+c: seven lines with 6 triple points and 48 nodes. It
has the same Chern numbers as our X_7.

- **No X_7 is isomorphic to S, even over Q̄.** S has 6 triple points (48 nodes), and none of our
  seven-line sub-arrangements has more than 5. Proposition 2.2 gives the rest.
- **Shared K3 pieces.** Four of the seven six-line sub-arrangements of S (those with 3 triple points)
  are projectively equivalent to our `6a` or `6c`, e.g. S minus a+b+c ≅ `6a`. Their double planes are
  isomorphic over Q̄. The other three have 4 triple points and do not occur among ours.
- **What transfers.** Stoll–Testa prove ρ(S̃) = 64 = h^{1,1} (their Theorem 1.2). By §6.1 applied to S,
  this forces every K3 piece of S to have T = 2. Hence ρ(K3_{6a}) = ρ(K3_{6c}) = 20, which is used above.
- **Methods.** Their methods transfer:
  - the automorphism group (their Theorem 1.1) has our analogue in Proposition 2.2;
  - the saturation of the curve lattice via Galois and automorphism actions;
  - the enumeration of low-degree classes in the Picard lattice (their §7).

  But the last of these needs the full Picard lattice. That is within reach only after the exact Picard
  numbers (§6.3) and generators are known, and for five of our eight surfaces the lattice is strictly
  smaller than H^{1,1}.

## 11. Reproducing

Run from the repository root:

- `python surfaces/invariants/<script>` uses the repository's `.venv` (sympy, python-flint).
- `sage-python surfaces/invariants/<script>` uses the Python of the Sage environment from `tools/`,
  which has numpy.

| script | interpreter | what | time |
|---|---|---|---|
| `arrangement.py` | python | arrangement data, D4 | < 1 s |
| `configurations.py` | python | automorphisms, orbits, names, sub-arrangement equivalences; writes `configurations.json` | 30 s |
| `invariants.py` | python | methods H, P, C; eigen-piece dimensions; thresholds; writes `invariants.json`, `invariants_table.md` | 2 s |
| `lines.py` | python | special lines, lifted curves, κ classes; writes `lines.json` | 3 s |
| `canonical.py` | python | Hilbert function of the ideal in degrees 1–3, p_g, P₂ | 3 s |
| `cuboid.py` | python | comparison with the cuboid arrangement; writes `cuboid.json` | 10 s |
| `pointcounts.py` | sage-python | brute-force F_p counts, singular points, e from counts, Weil, eigen-piece traces; writes `pointcounts.json` | 40 s |
| `k3pieces.py` | sage-python | Frobenius on the 16 six-line K3 pieces, p ≤ 47; composition of each X_A; writes `k3pieces.json` | 2 min |
| `k3check.sage` | sage (run from this folder) | independent recount for `6e`, `6g`, `6n` | 1 min |
| `picard.py` | python | Picard intervals; writes `picard.json` | < 1 s |

Order: `configurations.py` first; then `invariants.py` and `lines.py`; then the rest; `picard.py` after
`k3pieces.py`.

All arithmetic is exact except two floating-point steps:
- **Point-count interpolation** (`pointcounts.py`). `numpy.polyfit` only proposes the coefficients of
  each stratum polynomial from three primes. They are rounded to integers and checked exactly against
  the integer counts at all five primes. The exact stratum polynomials are also immediate from the
  combinatorics of §4.
- **Unit-circle test** for the irreducible factors of the Frobenius polynomials, which have simple roots.
  Cyclotomic factors are detected exactly.

## 12. Statements for Lean

Elementary or finite, ready to formalise now:

1. **Layout and symmetry.** The nine entries m + iS + jD fill the board as in §1. The 8 board symmetries
   act on (i, j) by the dihedral group, and the magic sums are preserved.
2. **Arrangement combinatorics.** Exactly 8 collinear triples among (1, i, j); exactly 8 triple and 12
   double points; no four concurrent lines (a determinant enumeration).
3. **Orbit counts.** 1, 3, 8, 16, 23, 23, 16, 8, 3, 1 orbits of D4 on k-subsets (Burnside or
   enumeration). The 28 representatives of `configurations.json` lie in distinct orbits, with the listed
   t₂, t₃ and node counts.
4. **Automorphism group.** Every projective map of Q³ (an invertible 3×3 rational matrix up to scalars)
   permuting the nine lines is one of the 8 (finite search over frames, or the proof of Proposition 2.1).
5. **Jacobian lemma.** For the relation matrix R of A and a support set Z, rank R_Z < k − 3 iff the
   vectors of A ∖ Z are dependent. Finite for each A.
6. **Numerical invariants.** The arithmetic identities for every k:
   - c₂ = 2^{k−4}(k² − 9k + 24), K² = 2^{k−3}(k − 6)²;
   - Σ_j C(k, 2j)(j−1)(j−2)/2 = (K² + c₂)/12;
   - p_g = Σ_j C(k, 2j)·C(j−1, 2);
   - Hirzebruch's polynomials agree with the strata count for all (t₂, t₃) with t₂ + 3t₃ = C(k, 2).
7. **Degeneracy (Lemma 9.2).** Entries are pairwise distinct and nonzero ⟺ F_Δ ≠ 0.
8. **Non-square ratios.** For each non-degenerate special line in §7, the stated identity l_c = κ l_d
   on L (a linear identity), and κ ∉ Q*², i.e. ¬∃ q : ℚ, q² = κ for κ ∈ {−1, ±2, ±3, 6, …}. Together these
   give the "finitely many rational points" half of Theorem 7.2 for special lines. The genus ≥ 5 half
   needs Faltings and enters as a named hypothesis.
9. **Even sets.** For each grid triple (a, b, c), the identity l_a − 2l_b + l_c = 0, hence
   x_a² + x_c² = 2x_b² on X_A.
10. **Bremner's square** lies on `7b`: its non-square cells are (−1, 0) and (−1, 1). It is in the D4-orbit
    of the representative ((−1,−1), (−1,0) released).

Not elementary (keep as named hypotheses): Pardini's decomposition, Hirzebruch's formulas, Faltings,
specialisation of Néron–Severi, Weil conjectures/Lefschetz trace formula, Lefschetz (1,1).

## 13. Next

Ordered by expected value:

1. **Referee §6.4 (the conflict with Auel–Singer, ρ(Ṽ) ≤ 496 vs ≥ 518).** It affects the nine-square
   track. Recompute a few of their intersection numbers through nodes, or verify our decomposition on a
   smaller case: our K3 X_B, where both sides are known.
2. **Exact Picard numbers of the open K3 types.** These are `6b` (19/20), `6d`/`6k`, `6f`/`6j`,
   `6h`/`6i`, `6l`, `6m`, `6n` (17/18) and `6o`. Use:
   - lower bounds from elliptic fibrations (pencils through triple points, Shioda–Tate) or from splitting
     curves (lines/conics meeting the sextic with even multiplicities);
   - upper bounds via van Luijk/Artin–Tate discriminants.

   Matching Auel–Singer's Table 2 orbit by orbit would close most cases at once. This gives the exact
   ρ(X̃_A) for all eight seven-square surfaces, and with generators, Stoll–Testa-style enumeration of
   curves of small canonical degree.
3. **Curves over conics.** Theorem 7.2 rules out lines; the next candidates are conics through many
   multiple points of the arrangement, or tangent to many cell lines. The genus of a lift is computed by
   the same Kummer count with branch points = points of odd contact. Hand to the curve-search track with
   the κ-criterion as a cheap first filter.
4. **`8a` double cover Z** (c₁² = 256 > c₂ = 224) and `9a`'s. Try explicit symmetric differentials on Z,
   or on the orbifold X_8a, which has K² − c₂^orb = 16 > 0. Even an incomplete computation would bound
   the node passages of genus ≤ 1 curves.
5. **Quotients with big cotangent bundle.** The Asega–De Oliveira–Weiss QS-bigness criterion
   (arXiv:1912.09566 and follow-ups) for quotients X̃_A/H with non-canonical quotient singularities.
   Bigness of a quotient's cotangent bundle pulls back. This is the only remaining route to
   quasi-hyperbolicity of a seven-square surface that §8 does not exclude. Coordinate with the quotients
   track.
6. **Lean:** items 2–9 of §12.

## References

- F. Hirzebruch, *Arrangements of lines and algebraic surfaces*, Arithmetic and Geometry II, Progr.
  Math. 36 (1983), 113–140; G. Barthel, F. Hirzebruch, T. Höfer, *Geradenkonfigurationen und
  algebraische Flächen* (1987).
- R. Pardini, *Abelian covers of algebraic varieties*, J. reine angew. Math. 417 (1991), 191–213.
- F. Bogomolov, *Families of curves on a surface of general type*, Dokl. Akad. Nauk SSSR 236 (1977).
- Y. Miyaoka, *The maximal number of quotient singularities on surfaces with given numerical
  invariants*, Math. Ann. 268 (1984), 159–171.
- S. Lu, Y. Miyaoka, *Bounding curves in algebraic surfaces by genus and Chern numbers*, Math. Res.
  Lett. 2 (1995), 663–676 (Theorem 1, Corollary 1).
- Y. Miyaoka, *The orbibundle Miyaoka–Yau–Sakai inequality and an effective Bogomolov–McQuillan
  theorem*, Publ. RIMS 44 (2008), 403–417 (Theorems 1.1, 1.3).
- F. Bogomolov, B. De Oliveira, *Hyperbolicity of nodal hypersurfaces*, J. reine angew. Math. 596
  (2006).
- X. Roulleau, E. Rousseau, *Canonical surfaces with big cotangent bundle*, Duke Math. J. 163 (2014),
  1337–1351 (Theorem 1), arXiv:1303.3377.
- N. Bruin, J. Thomas, A. Várilly-Alvarado, *Explicit computation of symmetric differentials and its
  application to quasi-hyperbolicity*, Algebra Number Theory 16 (2022), 1377–1405, arXiv:1912.08908
  (Theorem 1.4, Example 4.1, §7 table, Theorem 1.5).
- M. Stoll, D. Testa, *The surface parametrizing cuboids*, arXiv:1009.0388 (Theorems 1.1, 1.2, §7,
  Question 7.5).
- A. Auel, B. Singer, *The algebraic geometry of 3-by-3 magic squares of squares*, arXiv:2609.09351v1
  (Theorem 3, Table 2, Prop. 3.3, Remark 5.2).
- D. Carlson, *Rational curves on the surface of 3×3 magic squares of squares*, aiXiv:2612.00004.
- X. Chen, F. Gounelas, C. Liedtke, *Curves on K3 surfaces*, Duke Math. J. 171 (2022), 3283–3362.
- I. Dolgachev, *Classical Algebraic Geometry*, Cambridge Univ. Press (2012), §10.3 (Kummer surfaces
  and six lines tangent to a conic).
- E. Brieskorn, *Die Auflösung der rationalen Singularitäten holomorpher Abbildungen*, Math. Ann. 178
  (1968) (simultaneous resolution).
- B. De Oliveira, M. Weiss, *Resolutions of surfaces with big cotangent bundle and A₂ singularities*,
  arXiv:1912.09566.
