# Campedelli quotients, Chevalley–Weil twists and the square-class obstructions

Track `campedelli` (Stage II/III). Status labels as in the repository README. "Computer algebra" means an
exact computation by the scripts in this folder. Refereed (`reviews/campedelli/REPORT.md`); its six defects
are applied in this version (sections 3, 4.3, 4.5, 4.6, 5 and Outcome items 5–7). Continued in `PART2.md`.

## Outcome

1. **There is not one Campedelli quotient per configuration, there are 12 to 20** (Proposition 1).
   A free subgroup H ≅ (Z/2)³ of the covering group is the same thing as an *admissible Fano structure* L
   on the seven cells: seven triples forming a Fano plane, none of which is a collinear triple of the grid.
   The configurations `7a`–`7h` have 12, 14, 14, 16, 17, 16, 16, 20 of them (3, 14, 7, 8, 17, 4, 8, 10 up to the
   stabiliser, matching the quotients track's count). Each S_A^L = X_A/H_L is a *classical Campedelli
   surface* in the sense of Calabri–Mendes Lopes–Pardini (Example 1 of their paper): a (Z/2)³-cover of the
   plane branched on the seven cell lines, one A1 point over each collinear triple of A (2 to 5), the cover
   map is the bicanonical map, and X_A is its universal cover. *Written proof, unrefereed* (the free action
   itself is refereed in `surfaces/quotients/`).
2. **Theorem 1 (explicit Chevalley–Weil): proved.** Every rational point of S_A^L lies on exactly one twist
   X_A^d : d_c x_c² = l_c with d = h₋₁⊗(−1) + h₂⊗2 + h₃⊗3, h_p ∈ H_L = {0} ∪ {Fano lines of L}: 512 twists
   per L. The prime 3 occurs only when a *broken diagonal* of the grid (a line of the affine plane over F₃
   that is not a line over Q) lies in A and is a Fano line of L; **for `7a` the twists only involve −1 and 2**.
   This explains the observed group ⟨−1, 2, 3⟩ for every curve that descends to some S_A^L over Q with a
   rational point (Theorem F of `exotic/second/` explains it for negative curves by another route; the two
   are compared in section 4.5). *Written proof, unrefereed*; checked on 683 points of known curves and on
   every point of height ≤ 25 of all S_A^L(Q), no exception (computer algebra).
3. **"Every obstruction is a twist class" holds for almost all, but not all, known curves** (Proposition 3).
   Of the 72 non-degenerate curves over Q with lifts of genus ≤ 1 (69 census lines and conics, the census
   quartic Φ, the quartic Γ_A2 and the quintic of `surfaces/quotients/`), 69 descend to a curve over Q on
   some S_A^L, and their obstruction constants κ are *exactly* the restriction of a non-trivial Campedelli
   twist. **Three do not descend to any S_A^L over Q**: the conic
   8m² − 8mS − 16S² − 9D² = 0 on `7d` (genus 1) and on `7g` (genus 0), and the quartic Γ_A2 of the quotients
   track (Theorem 7 there; `7d`, genus 0). Their obstructions lie in the *ramified* part: for every admissible
   L some product over a complement of a Fano line is a non-square constant (for Γ_A2 this is forced by the
   combinatorics, Lemma 3.2). Their constants are still in ⟨−1, 2, 3⟩; Lemma 3.3 explains the primes for
   every curve by reduction modulo p. *Computer algebra plus written proof, unrefereed.*
4. **Local solubility (Theorem 2): only 19 to 41 twists per configuration survive.** Of the 5,000–7,300
   twists in the union over L, exactly 31, 40, 39, 34, 34, 19, 41, 36 (`7a`–`7h`) have points with nine
   distinct non-zero entries over R and every Q_p. Each is a Diophantine problem of the prize's kind
   ("seven entries in prescribed classes d_c times squares"); the trivial twist is one of them. *Computer
   algebra (exact) on top of written local criteria, unrefereed.*
5. **Non-trivial twists carry non-degenerate rational points; the trivial twist is the locally largest.**
   A search on all 274 locally soluble twists (three square roots ≤ 600) finds non-degenerate points on 20
   twists: on at least 5 of them infinitely many — 3 along genus-0 lifts of census lines (e.g. `7c`, entries
   in the classes (1, 1, 1, −2, 1, −2, −2)·□ along 3m + S + D = 0) and 2 along a genus-one lift of rank 1
   (`7h`, through the board 98 71 50 / 25 73 121 / 96 75 48, seven entries in {1, 2, 3, 6}·□, and its mirror
   image; corrected after review, see section 5) — and sporadic points on the others. On the trivial twist only
   Bremner's square. By Monte Carlo the trivial twist has at least 35 times more local points (at ∞, 2, 3)
   than any other locally soluble twist: **local solubility does not explain why the known curves avoid it.**
6. **Proposition 4: the obstruction is read off at crossing points.** If a curve over Q has a rational place
   over a crossing point P₀ of the seven lines, every relation T ∈ N avoiding the cells that vanish at P₀ has
   constant κ(T) = ∏_T l_c(P₀), a product of grid determinants. For 53 of the 71 parametrised non-degenerate
   curves (all lines, the conics through crossing points, Γ_A2, the quintic) some such tested relation has a
   non-square value, which explains their obstruction; the 18 others are conics tangent to five or six cell
   lines. (That no crossing point has all its non-zero cell values in one square class is true but not
   sufficient by itself: the relation must lie in N and avoid the vanishing cells.) *Written proof plus
   computer algebra.*
7. **Twist versus Theorem F** (section 4.5): where the H_L-cover of a curve is geometrically split (genus 0,
   or genus 1 with N + W_L = E), the twist of the curve and the field of definition of its lifted components
   are the same datum (δ restricted to N is κ); when the cover is not split, δ|_N = κ leaves a stabiliser
   term (the quintic has eight such descended images). The bad primes of the covers match Theorem F on `7a`
   (⟨−1, 2⟩); on `7f` they do not, and combining both: *a negative curve of genus ≤ 1 over Q on the hourglass,
   with geometrically split H_L-cover and a rational place on its normalisation, lies on the trivial twist or
   on one of six sign twists.* The rank-8 lattice of S_A gives geometric information only; it carries no rule
   identifying point twists.
8. **Néron–Severi of S̃_A^L** (section 6): NS/tors ≅ I_{1,7}, K^⊥ ≅ E₇(−1) containing seven explicit
   orthogonal roots (the nodes and one class per character); a rational basis with diagonal form. The
   enumeration of curve classes is not done (Next, item 1).

No new magic square with seven square entries was found.

## 1. Setting

Cells c = (i, j) ∈ {−1, 0, 1}², forms l_c = m + iS + jD, seven-cell sets A as in
`surfaces/invariants/NAMES.md`. X_A ⊂ P⁶: x_c² = l_c (c ∈ A), with covering group G = (Z/2)^A / diagonal
(sign changes of the x_c). The characters of G are the even subsets T ⊂ A (eigenfunction ∏_{c∈T} x_c).
For a rational point P = (m : S : D) with l_c(P) ≠ 0 (c ∈ A), its **class vector** is
d(P) = (l_c(P) mod Q*²)_{c∈A} modulo the diagonal; P lifts to X_A(Q) iff d(P) = 0.
For a prime p, e_p(P) ∈ F₂^A is the vector of v_p(l_c(P)) mod 2 for primitive integral (m, S, D).

Grid facts used below (checked by `campedelli.py`): the determinant of three grid vectors (1, i, j) lies in
{0, ±1, ±2, ±3, ±4}; it is 0 for the 8 collinear triples, and ±3 exactly for the 4 *broken diagonals*
{(−1,−1),(0,1),(1,0)}, {(−1,1),(0,−1),(1,0)}, {(−1,0),(0,−1),(1,1)}, {(−1,0),(0,1),(1,−1)}, which together
with the 8 collinear triples form the 12 lines of the affine plane F₃² = {−1,0,1}².

## 2. The Campedelli quotients (task 1)

**Fano structures.** A labelling λ : A → F₂³ \ {0} (a bijection) defines the Fano structure L(λ): the seven
triples with λ_a + λ_b + λ_c = 0. Two labellings give the same structure iff they differ by GL₃(F₂); there
are 7!/168 = 30 structures on a 7-set. L is **admissible** if no collinear triple of A is a Fano line.

**Proposition 1.** *Let L be admissible, λ a labelling inducing it.*
1. *H_L = {1} ∪ {σ_U : U a Fano line}, σ_U changing the signs of x_c for c ∈ U, is a subgroup ≅ (Z/2)³ of G
   acting freely on X_A. Every subgroup of G of order 8 acting freely is of this form.*
2. *Its annihilator in the character group is W_L = {∅} ∪ {A \ U : U a Fano line}, and
   E/W_L ≅ F₂³ via T ↦ Σ_{c∈T} λ_c (E = even subsets of A). So the characters of H_L are the classes of pairs
   {a, b} ⊂ A, and {a, b} ≡ {a', b'} iff λ_a + λ_b = λ_{a'} + λ_{b'}.*
3. *S_A^L = X_A/H_L → P² is the Galois (Z/2)³-cover branched on the seven cell lines of A, the line of c
   having inertia λ_c. It is the cover of Calabri–Mendes Lopes–Pardini, Example 1, with D_{λ_c} = line c and
   L_i = O(2); their two conditions (at most three lines through a point; the labels of three concurrent lines
   do not sum to 0) are exactly "A is a configuration" and "L is admissible".*
4. *S = S_A^L has exactly one singular point, an A1 point, over each collinear triple of A (t₃ = 5, 4, 4, 3,
   3, 3, 3, 2 for `7a`–`7h`); the fibre has 8, 4, 2, 1 points over a point off the lines, on one line, on two
   lines, on three. Its minimal resolution S̃ is minimal of general type with p_g = q = 0, K² = 2, e = 10,
   b₂ = 8; 2K_S = π*O(1), K_S is ample and π is the bicanonical map. π₁(S̃) = H_L and X̃_A → S̃ is the
   universal cover.*
5. *The numbers of admissible structures are 12, 14, 14, 16, 17, 16, 16, 20 for `7a`, …, `7h`
   (3, 14, 7, 8, 17, 4, 8, 10 up to the stabiliser of A).*

*Proof.* (1) The elements of G are the classes of subsets U ⊂ A (modulo complement); σ_U is free iff it has
no fixed point, i.e. iff neither the lines of U nor those of A \ U are concurrent; as at most three cell
lines are concurrent, this means |U| ∈ {3, 4} and U (or A \ U) is not a collinear triple. A subgroup of
order 8 all of whose seven non-trivial elements are non-collinear triples (mod complement), closed under
U + U' (symmetric difference, mod complement), is the set of lines of a Fano structure: two triples in it
meet in exactly one cell (their sum must again have size 3 or 4), which is the axiom system of the Fano
plane on seven points. (2) |T ∩ U| is even for all lines U iff T is ∅ or the complement of a line; the map
T ↦ Σλ_c kills W_L (four labels off a line form an affine plane of F₂³, sum 0) and is onto, so it is an
isomorphism by dimension. (3) The quotient G → G/H_L ≅ F₂³ sends the inertia element of line c (the sign
change of x_c) to λ_c; the rest is Pardini's description of abelian covers (Pardini, J. reine angew. Math.
417 (1991), Prop. 2.1, Cor. 3.1), with 2L_χ = Σ_{c: χ(λ_c) ≠ 1} line c = 4H for each of the seven non-trivial
characters χ. (4) Local structure: over a point on k = 1, 2, 3 lines with independent labels the local
cover is (Z/2)^k-Galois branched on k lines, smooth for k ≤ 2 and the A1 cone z² = x² + y² for k = 3
(admissibility makes the three labels of a collinear triple independent); this is CMP's §5, Example 1 as
well. Pardini's formulas give χ(O) = 1 + 7·χ(O(−2)) = 1 and p_g = 7·h⁰(O(−1)) = 0; q = 0;
K_S = π*(K_{P²} + ½·7H) = ½π*H, so K² = 8/4 = 2, K ample, and |2K| = π*|O(1)| (CMP). The Euler number:
with t₂ double and t₃ triple points of the seven lines (t₂ + 3t₃ = 21),
e(S) = 8(3 − 14 + t₂ + 2t₃) + 4(14 − 2t₂ − 3t₃) + 2t₂ + t₃ = 10 − t₃, and e(S̃) = 10. The universal cover
statement is the quotients track's Proposition 1 (refereed) and agrees with Mendes Lopes–Pardini–Reid,
Corollary 1.2 (an étale cover of degree 8 of a Campedelli surface is its universal cover). (5) `campedelli.py`
(all 5040 labellings of each A). ∎ *(written proof, unrefereed; (5) computer algebra.)*

**The three independent classes.** By (2), the étale double covers of S̃ (equivalently Pic(S̃)[2] ≅ (Z/2)³)
are given by the pair products l_a l_b, two pairs giving the same cover iff their label sums agree. On S the
function ∏_{c∈T} l_c / l_0^{|T|} (T even) has divisor 2·(Σ_{c∈T} R_c − (|T|/2)·π*l_0) as a Weil divisor
(R_c the reduced preimage of line c), so it is "unramified"; it is a square of a function iff T ∈ W_L.
Concretely, with a fixed cell a₀ the three products l_{a₀} l_{b_k} with λ_{b_1}, λ_{b_2}, λ_{b_3} chosen so that
λ_{a₀} + λ_{b_k} form a basis of F₂³ give the three classes. The twist of a rational point P (below) is the
homomorphism F₂³ → Q*/Q*², λ_a + λ_b ↦ l_a(P) l_b(P).

**Prize reformulation.** For any one admissible L: X_A carries a curve of geometric genus ≤ 1 over Q with
infinitely many non-degenerate rational points iff S_A^L carries a curve over Q of geometric genus ≤ 1, not
in the degenerate locus, with infinitely many rational points of trivial twist. (A component of the
preimage containing infinitely many lifted points is geometrically irreducible and defined over Q; it is
étale over the curve, so it has the same geometric genus when that genus is 0 or 1.) On a curve of genus 0
over Q, and on a genus-1 curve whose H_L-cover is geometrically trivial, the twist is constant; on a genus-1
curve with a geometrically non-trivial cover it varies by a 2-descent map.

## 3. Theorem 1: explicit Chevalley–Weil (task 1)

**Lemma 1.1 (primes ≥ 5).** *Let (m, S, D) ∈ Z³ be primitive and p ≥ 5. The set Z_p = {c : p | l_c(m, S, D)}
of the nine cells is empty, one cell, two cells, or a collinear triple.*

*Proof.* Z_p is the set of grid vectors (1, i, j) in the plane orthogonal to (m, S, D) mod p. Three of them
in it have determinant ≡ 0 mod p, hence determinant 0 (it lies in {0, ±1, ±2, ±3, ±4}): they are collinear.
Four would contain three collinear ones and a fourth collinear with two of them, i.e. four collinear grid
points, which do not exist. ∎

**Lemma 1.2 (p = 3, p = 2).** *For primitive (m, S, D): Z₃ is empty or a line of the affine plane
F₃² = {−1,0,1}² (three cells: a collinear triple or a broken diagonal). Z₂ is empty or the union of two of the
four parity classes K₀₀ = {(0,0)}, K₁₀ = {(±1,0)}, K₀₁ = {(0,±1)}, K₁₁ = {(±1,±1)}.*

*Proof.* Mod 3 the grid is all of F₃² and Z₃ is the zero set of the affine function (i, j) ↦ m + iS + jD,
empty (if 3 | S, D) or a line. Mod 2, l_c depends only on (i, j) mod 2 and the zero set of a non-constant
affine function on F₂² has two points. ∎

**Theorem 1.** *Let L be admissible and P a rational point of S_A^L. Then P lies on exactly one twist
X_A^d → S_A^L (the class of the H_L-torsor X_A ×_S P), and d ∈ H_L ⊗ ⟨−1, 2, 3⟩. If P is off the lines of
A, then, writing d = h₋₁⊗(−1) + h₂⊗2 + h₃⊗3 with h_p ∈ H_L,*
1. *h₃ = 0 or a broken diagonal of the grid contained in A that is a Fano line of L (a labelling can have
   several such lines: one labelling of `7e` and two of `7h` have two; a given point has at most one non-zero
   prime-3 support);*
2. *h₂ is 0 or a Fano line U such that U or A \ U lies in a union of two parity classes;*
3. *h₋₁ is the sign vector of P modulo the global sign (P lies in a real region whose sign vector is 0 or a
   Fano line of L).*
*In particular the twists of `7a` (no broken diagonal in A) involve only −1 and 2, and so do those of every
L without a broken-diagonal Fano line.*

*Proof.* First let P be off the lines of A. Its fibre in X_A has a rational point iff d(P) = 0; P lifts to
S_A^L(Q) iff ∏_{c∈T} l_c(P) is a square for every T ∈ W_L, i.e. iff d(P) ⊥ W_L, i.e. d(P) ∈ H_L ⊗ Q*/Q*²
(the pairing between (Z/2)^A/diag and E is perfect and W_L^⊥ = H_L). Take (m, S, D) primitive and a prime p.
The parity vector e_p ∈ F₂^A is supported in Z_p ∩ A and satisfies Σ_c e_c λ_c = 0 (it is orthogonal to
W_L). For p ≥ 5 its support is (Lemma 1.1) at most two cells, whose labels are distinct and non-zero, or a
collinear triple, whose labels are independent because L is admissible; in each case Σ e_c λ_c ≠ 0 unless
e_p = 0. So v_p(l_c(P)) is even for all c ∈ A and p ≥ 5, and d_c ∈ ⟨−1, 2, 3⟩. For p = 3 the support is a
subset of an F₃-line (Lemma 1.2) with label sum 0: empty or a triple that is a Fano line, hence not a
collinear triple, hence a broken diagonal: (1). For p = 2 the support has label sum 0, so it is 0, a Fano
line U or A \ U (the all-ones vector would need |Z₂ ∩ A| = 7 > 6): (2). (3) is the definition of the sign.
If P lies on one line c of A, the same argument runs with A \ {c}: the class is determined by its values on
E_c = even subsets of A \ {c} (E_c + W_L = E), and a support of size ≤ 2 inside Z_p \ {c} with label sum
condition orthogonal to W_L ∩ E_c forces {a, b, c} to be a Fano line through c and a collinear triple at
once, impossible (a single cell a fails because a lies off two of the three Fano lines through c). Over a
crossing point of the arrangement, P is that point (the primitive cross product of two grid vectors), and its
non-zero cell values are determinants in {±1, ±2, ±3, ±4} divided by a common factor. ∎ *(written proof, unrefereed.)*

*Remark (the conceptual form).* For p ≥ 5 the reduction of the arrangement mod p has the same incidences
(the determinants are units), so H_L acts freely on every fibre of the model {x_c² = l_c} over Z[1/6]
(over Z[1/2] when no broken diagonal is a Fano line), and the quotient map is an H_L-torsor there. The twist
of a rational point is then the restriction of this torsor to Spec Z[1/6], an element of
H¹(Z[1/6], μ₂)³ = ⟨−1, 2, 3⟩³: this is Chevalley–Weil. The elementary proof above avoids models.

**Checks** (`verify_points.py`, computer algebra): (a) along every curve of section 4, 21,982 points
(|t|, |u| ≤ 10) were tested; 683 (point, L) pairs lie on S_A^L(Q) and all satisfy Theorem 1 and give the twist
predicted in `reconcile.json`; none of these points is non-degenerate. (b) All primitive points of P²(Q)
with max |coordinate| ≤ 25 on all S_A^L(Q), all eight configurations: 667 (point, L) hits, all satisfying Theorem 1,
none non-degenerate.

## 4. Reconciliation with the known curves (task 2)

`reconcile.py` recomputes, for every curve over Q with a parametrisation and every configuration where its
lift has genus ≤ 1, the relation group N = {T ∈ E : ∏_T l_c is constant × square on the curve} and the
constants κ : N → Q*/Q*² (B, r, genus and every census relation agree with `census.json`: 0 mismatches), and
then for each admissible L:

- the image of the lift in S_A^L is defined over Q iff κ is trivial on N ∩ W_L (otherwise the obstruction
  lies in the *ramified part*: a complement of a Fano line has non-square product);
- if so, its twist is κ on N/(N ∩ W_L) ⊂ E/W_L; when N + W_L = E (always for genus-0 lifts) it is a full
  twist d ∈ H_L ⊗ Q*/Q*², written out in `reconcile.json`.

**Proposition 3 (computer algebra, exact).**

| source | records | non-degenerate | of which descend to some S_A^L over Q | twist primes |
|---|---:|---:|---:|---|
| `search/low-degree/census.json`, k = 7, over Q (lines, conics) | 91 | 69 | 67 | ⊂ {−1, 2, 3} |
| `surfaces/quotients/` quartic Γ_A2 (Thm 7), quintic (§4.1) | 2 | 2 | 1 (the quintic) | {−1} |
| `carlson/` web leaves (S = 0, D = 0, Γ±, nine cell lines), all eight configurations | 82 | 14 (Γ±) | 14 | {3} |
| census quartic Φ (genus 1, `7g`; section 4.3) | 1 | 1 | 1 | {2, 3} |

Every degenerate record
descends as well; S = 0, D = 0 lie on the trivial twist for every L, as they must (they carry boards with
repeated entries).

**The three exceptions** (κ non-trivial on N ∩ W_L for *every* admissible L):

| curve | configuration | lift genus | obstruction in every W_L |
|---|---|---|---|
| 8m² − 8mS − 16S² − 9D² = 0 (census) | `7d` (16 L) | 1 | a 4-set product is 3 or 6 times a square |
| same conic (census, other cell set) | `7g` (16 L) | 0 | a 4-set product is 3 or 6 times a square |
| Γ_A2: D⁴ + 4D²Sm − 2D²m² − 4Sm³ + 5m⁴ = 0 | `7d` (16 L) | 0 | {three cells of one row, one of the other} has product −□ |

**Lemma 3.2.** *Let A ⊃ two collinear triples R₀, R₁ and a seventh cell e (the configuration of Γ_A2: rows
i = 0, −1 and the cell m + S, in the quotients track's coordinates). Every admissible L has a Fano line through
e containing two cells of the same R_k.* Hence on any curve where the cells of R₀ are κ·□ and those of R₁ are
−κ·□ (κ a varying function), as on Γ_A2, every W_L contains a 4-set R_k ∪ {x} with product −□, and the curve
does not descend to any S_A^L over Q.

*Proof.* Otherwise the three lines through e pair R₀ with R₁ perfectly; the other four lines each meet those
three lines in one cell, so they are transversals of the three pairs, encoded by vectors in F₂³ at pairwise
Hamming distance 2: an even-weight or odd-weight set of four vectors, which contains (0,0,0) or (1,1,1),
i.e. R₀ or R₁ itself — a collinear triple as a Fano line, contradicting admissibility. ∎
*(written proof, unrefereed; also confirmed by `reconcile.json`.)*

**Lemma 3.3 (why only 2 and 3).** *Let Γ ⊂ P² be geometrically integral over Q, T ∈ N, and p a prime such that
the reduction of the closure of Γ in P²_{Z_p} has a component of multiplicity one not contained in any of the
lines l_c ≡ 0 mod p, c ∈ T. Then v_p(κ(T)) is even.* (At the generic point of that component the local ring
of the closure is a discrete valuation ring with uniformiser p; there ∏_T l_c / l₀^{|T|} is a unit, while
κ(T)·h² has valuation v_p(κ(T)) + 2v(h).) The lemma gives no prime bound when the special fibre lies in the
relevant branch lines: the line l_a = 5 l_b has relation constant 5 and reduces to a branch line at 5. For the
census lines through two crossing points, p | κ forces the line to coincide with a cell line mod p, and only
2 and 3 occur. Theorem 1 is the mechanism forced by *rational points* on S_A^L.
*(written proof; refereed with this restriction, `reviews/campedelli/`.)*

### 4.3 The genus-one quartic Φ

Φ : (m² + 4mS − 3S² − D²)² = 8S²((m − S)² − D²) on `7g` (census cell set, free cells (0,0), (1,0)) has
geometric genus 1 and B = 0, so the ratio lemma for rational curves does not apply; `phi_twist.sage` computes
N with the function-field criterion (T ∈ N iff ½·div(∏_T l_c) is principal, then κ(T) = ∏_T l_c · g²).
Result: dim N = 4 (the census lists three of its four generators; the fourth is
{(−1,−1), (−1,0), (0,−1), (1,−1)} with κ = 2) and κ takes exactly the values 2, 3, 6. Φ descends to S_A^L over Q
for 4 of the 16 admissible L, with twists (on the census cell order (−1,−1), (−1,0), (−1,1), (0,−1), (0,1),
(1,−1), (1,1)) d = (1, 6, 2, 1, 3, 3, 2) and (1, 3, 2, 6, 2, 1, 6). Both fail to be soluble at Q₂ and Q₃, so
the images of Φ on S_A^L have no rational points on the open part where the kept entries are non-zero. They
do have rational points on the nodal model: the cusps (±1 : 0 : 1) of Φ are kept triple points, and each
image contains the unique rational node above each cusp (*correction after review*: the first version said
the images have no rational points). *(computer algebra, exact.)*

### 4.4 Which twists carry curves, and which carry points

A curve Γ lies on the twist X_A^d (contains a component of its lift there) iff d|_N = κ. `curves_on_twists.py`
attaches every known curve to all such d (moving it to the canonical cell set of `NAMES.md`), and
`summary.py` matches the points of section 5 against the known curves and their images under Stab(A)
(`summary.md`):

| A | locally soluble twists | carrying a known non-degenerate curve of genus ≤ 1 | with non-degenerate points found | of these, points on a known curve |
|---|---:|---:|---:|---:|
| 7a | 31 | 4 | 0 | 0 |
| 7b | 40 | 17 | 1 (trivial: Bremner) | 0 |
| 7c | 39 | 2 | 3 | 1 |
| 7d | 34 | 5 | 4 | 2 |
| 7e | 34 | 12 | 3 | 1 |
| 7f | 19 | 4 | 0 | 0 |
| 7g | 41 | 5 | 2 | 0 |
| 7h | 36 | 19 | 7 | 7 |

Every known non-degenerate curve lies on some twists (8^r of them in ⟨−1,2,3⟩), of which 0 to 6 are locally
soluble; none is the trivial twist (Proposition 3). The trivial twist carries only degenerate known curves
(S = 0, D = 0 and their images), and Bremner's square.

### 4.5 Relation to Theorem F of `exotic/second/` (field of definition)

The two results are about the same datum seen from two sides.
- For a curve Γ over Q with lift data (N, κ): the components of its lift to X_A are defined over
  Q(√κ(T) : T ∈ N) (Proposition C2 of `search/low-degree`). If its image C on S_A^L is defined over Q
  (κ trivial on N ∩ W_L) and its H_L-cover is geometrically split (N + W_L = E: always for genus 0), the
  twist δ ∈ Hom(E/W_L, Q*/Q*²) of C (of any rational place on its normalisation) restricts to κ on N and the
  two determine each other; δ(χ) is the character by which Galois swaps the two components of the preimage
  of C in the étale double cover S_χ of S_A^L, which is what Theorem F controls, so for such a negative curve
  Theorem F gives δ ∈ H_L ⊗ Γ_A. When N + W_L ≠ E (geometrically non-split cover, e.g. the eight descended
  images of the quintic), δ|_N = κ|_N still holds at rational places but δ is not determined by κ: a
  stabiliser term remains, and twists vary along the curve. At a singular rational point there need not be a
  rational place on the normalisation; the statements apply at rational places.
- The mechanisms differ. Theorem F needs negativity and no rational point; Theorem 1 needs a rational point
  of S_A^L and no negativity (it covers isolated points such as the sporadic boards of section 5).
  Theorem F also covers the three ramified exceptions, which Theorem 1 does not.
- Per-configuration groups. The bad primes of the étale covers X_A → S_A^L are {2} when no broken diagonal
  is a Fano line, {2, 3} otherwise. On `7a` (no broken diagonal) Theorem 1 gives ⟨−1, 2⟩, the same group as
  Γ_{7a}. On `7f` Theorem 1 allows ⟨−1, 2, 3⟩ but Γ_{7f} = ⟨−1, 3⟩, while every locally soluble twist of
  `7f` lies in ⟨−1, 2⟩ (section 5). **Combined: a negative curve of genus ≤ 1 over Q on `7f` whose H_L-cover
  is geometrically split and which has a rational place on its normalisation lies on the trivial twist or on
  one of the six pure sign twists of `twists.md`.** The genus-one case with a non-split cover is not covered.
  On the other six configurations the groups agree.
- Galois-invariant classes of S̃_A^L: K and the E_i are defined over Q, and
  Galois acts on r_T by the character of c_T (the del Pezzo character of `exotic/second`, §2.1: the halves
  M± of a diagonal are defined over Q(√c_T)); the invariant part of NS(S̃)⊗Q is ⟨K, E_i, r_T : c_T ∈ Q*²⟩.
  The lattice of S_A alone gives geometric information only and no rule identifying twists: a curve over Q
  has a Galois-invariant class on S̃ whatever its twist, and the twist is the Galois action on the classes of
  its preimages in the étale covers (rank 54–61), not on S̃ (rank 8).

### 4.6 Proposition 4: the constants are values at crossing points

**Proposition 4.** *Let Γ ⊂ P² be a geometrically integral curve over Q, A a seven-cell set, (N, κ) the lift
data, and P̃₀ a rational point of the normalisation of Γ over a point P₀ ∈ P²(Q). Let Z(P₀) be the cells of A
vanishing at P₀. Then κ(T) = ∏_{c∈T} l_c(P₀) mod Q*² for every T ∈ N with T ∩ Z(P₀) = ∅.*

*Proof.* On the normalisation f_T = ∏_T l_c / l₀^{|T|} = κ(T)·h², and div f_T = 2 div h has no component at
P̃₀ because f_T is a unit there; so h(P̃₀) ∈ Q* and κ(T) = f_T(P₀)/h(P̃₀)². ∎ *(written proof, unrefereed.)*

Taking P₀ a crossing point of the lines of A (two or three cells vanish), the values l_c(P₀) are grid
determinants in {±1, ±2, ±3, ±4} up to a common factor (this is Proposition W of `exotic/second` from the
curve side). **No crossing point of any of the eight configurations has all its non-zero cell values in one
square class** (`crossing_explain.py`, all 114 crossing points); this alone is not sufficient. What
Proposition 4 gives is: *a curve over Q with a rational place over a crossing point P₀, whose relation group
N contains some T ⊂ A ∖ Z(P₀) with ∏_T l_c(P₀) not a square, is obstructed, with that constant*. A curve
carrying infinitely many seven-square boards must have N ∩ E_{A∖Z(P₀)} inside the kernel of the class vector
of P₀ at every rational place over a crossing point: a cheap necessary condition for searches.

Check (`crossing_explain.py`, exact): the evaluation identity holds on every record. Of the 69 non-degenerate
census curves over Q, 51 have their obstruction already non-trivial at a crossing point they pass through
(all lines and the conics through crossing points), and so do Γ_A2 and the quintic; the remaining 18 are
conics tangent to five or six cell lines (Carlson's conics and three others), which pass through no crossing
point; for them Proposition 4 evaluates κ at the tangency points instead, which are not special.

## 5. Local solubility and points on the twists (task 3)

**Local criteria** (`local.py`). For a place v let Loc_v(A) be the set of class vectors (l_c(P) mod Q_v*²)
modulo the diagonal, P ∈ P²(Q_v) off the lines of A. X_A^d has a Q_v-point with nine distinct non-zero
entries iff the class vector of d lies in Loc_v(A) (the set realising a vector is open, the degenerate locus
is nowhere dense).
- v = ∞: the sign vectors of the regions; there are 22 − t₃ regions (P²(R) has Euler characteristic 1, so
  regions = 1 + Σ_points (m_P − 1)), and all are found.
- v = 2, 3: exact recursion on p-adic discs of the three affine charts. On a disc of radius p^{−n} a form
  takes the values l(centre) + p^{n'}Z_p; its class is constant once n' − v(l(centre)) ≥ 1 (p odd), ≥ 3
  (p = 2); a form is free when 0 is a value (then all classes occur). A disc is final when at most one form
  is free, or when the free forms pass through a common rational point inside it: two independent free
  forms take every pair of classes, three concurrent ones l₃ = αl₁ + βl₂ exactly the triples with Hilbert
  symbol (αc₁c₃, βc₂c₃)_p = 1 (scaling by p^{2k} stays in the disc's lattice of values).
  |Loc₂| ≈ 4,600–5,100 of 8⁶ = 262,144 vectors, |Loc₃| ≈ 277–300 of 4⁶.
- 5 ≤ p ≤ 343: the twists are units at p; a point of P²(F_p) with the right Legendre symbols off the lines
  through it lifts (Hensel; the lines through it are free; Hilbert symbols of units are trivial at odd p).
- p > 343: always soluble. The resolution X̃^d has good reduction (the arrangement mod p has the same
  incidences), b₁ = b₃ = 0, b₂ = 78, so #X̃^d(F_p) ≥ p² + 1 − 78p; at most 7·32(p+1) points lie over the
  cell lines and 40(p+1) on exceptional curves, which leaves points for p > 343.

**Theorem 2.** *The numbers of twists in D_A = ∪_L H_L ⊗ ⟨−1, 2, 3⟩ and of those locally soluble everywhere
are:*

| A | admissible L | twists in D_A | fail at ∞ | fail at 2 | fail at 3 | fail at some 5 ≤ p ≤ 343 | **locally soluble** |
|---|---:|---:|---:|---:|---:|---:|---:|
| 7a | 12 | 4,999 | 4,016 | 4,908 | 4,512 | 224 | **31** |
| 7b | 14 | 5,552 | 4,028 | 5,431 | 5,024 | 612 | **40** |
| 7c | 14 | 5,678 | 4,232 | 5,569 | 5,194 | 732 | **39** |
| 7d | 16 | 6,105 | 4,496 | 5,996 | 5,572 | 1,070 | **34** |
| 7e | 17 | 6,483 | 4,880 | 6,354 | 5,944 | 1,208 | **34** |
| 7f | 16 | 6,273 | 4,952 | 6,206 | 5,804 | 0 | **19** |
| 7g | 16 | 6,105 | 4,648 | 5,955 | 5,572 | 336 | **41** |
| 7h | 20 | 7,288 | 5,500 | 7,108 | 6,756 | 1,176 | **36** |

*The full lists are in `twists.md` (each twist with h₋₁, h₂, h₃ and the number of L containing it).* No
3-soluble twist has h₃ outside {0, broken diagonals}, as Theorem 1(1) predicts locally.
*(computer algebra, exact, on top of the written criteria; unrefereed.)* For the hourglass `7f` no locally
soluble twist involves 3 (every one of its 5,696 twists with a factor 3 fails at Q₃), so the hourglass
conics over Q(√3), whose twists involve 3, carry no rational point of S_A^L: their images there are pointless
curves of genus 0.

**Points** (`searchtwists.py` with the compiled `twistsearch.c`; three cells of A set to d_a x², d_b y²,
d_c z² with 1 ≤ x, y, z ≤ 600, the other four tested; every hit re-verified with exact integers in Python;
`search_N600.json`, 9 minutes in total). Non-degenerate points were found on 20 of the 274 locally soluble
twists; on the trivial twists only Bremner's square (`7b`, found again as (180625 : −41496 : −138600) in the
canonical coordinates). Three twists carry many points, all on genus-0 lifts of census lines (`7c`: 94
points on 3m + S + D = 0, twist (1, 1, 1, −2, 1, −2, −2); `7d`: 90 and 65 points on 2m + S = 0 and its mirror
image, twists with −1 and 3): infinite families of magic squares with seven entries in fixed non-trivial
classes d_c·□. The others are single points: eight of them (seven on `7h`, one on `7e`) lie on genus-1 lifts
of census lines and conics, and eight more, like
Bremner's square on the trivial twist, lie on no known curve. Examples (board layout, free cells in brackets):

| A | board | classes of the seven cells |
|---|---|---|
| 7h | 98 [71] 50 / 25 [73] 121 / 96 75 48 | 1, 2, 3, 6 times squares (on m − 2S + D = 0, the image of the census line m − 2S − D = 0; genus-1 lift) |
| 7c | 48672 72962 9409 / 4418 43681 82944 / [77953] 14400 [38690] | squares and twice squares (no known curve) |
| 7d | −7056 [9839] 12769 / [25009] 5184 −14641 / −2401 529 17424 | seven signed squares; the free entries 9839 and 25009 are not squares (no known curve) |
| 7g | −22801 98 140450 / 202500 [39249] −124002 / −61952 78400 [101299] | ±1, ±2 times squares (no known curve) |

(The `7d` board, with seven signed squares, is of the kind recorded by Morgenstern on multimagie; it is on
the twist with h₋₁ only. *Correction after review:* the first version claimed eight signed squares.) For the first example the genus-1 lift is the intersection b² = 6(e² − a²),
c² = 4e² − 3a² (with S = 3a²λ, D = λ(3a² − b²)), through (a, b, c, e) = (5, 12, 11, 7). Its Jacobian is
y² = x³ − 156x + 560, conductor 576, of rank 1 (`rank7h.gp`: PARI `ellrank` returns [1, 1, 0, [[−8, 36]]];
2·(−8, 36) has x = 65/4, so the point has infinite order). Hence this twist and its mirror image under
S ↔ D carry infinitely many non-degenerate points: five locally soluble twists carry infinite families.
*Correction after review:* the first version of `rank7h.gp` divided the quartic by its content 24, whose
square class 6 is not trivial, and so computed a quadratic twist (conductor 24, rank 0); the content is
now kept. No other rank in this report was computed. Ranks of the other genus-1 lifts with points: Next.

**Local weights (numerics, Monte Carlo, `local_density.py`, 10⁵ samples per place, seed 1).** The product of
the densities at ∞, 2 and 3 is 1.5–1.9·10⁻⁴ for the trivial twist of every configuration and at most 4.3·10⁻⁶
for every other locally soluble twist (the largest being the twists of the genus-0 families above); the
trivial twist owns the neighbourhood of the constant board (1 : 0 : 0) at every place. So the trivial twist
has by far the most local points, and the absence of known curves on it is not a local phenomenon.

## 6. The Néron–Severi lattice of S̃ (task 4, first part)

Let S̃ = S̃_A^L, t = t₃(A) its number of nodes with exceptional curves E_1, …, E_t, and G' = G/H_L ≅ F₂³
the Galois group of the bicanonical map, acting on S̃.

**Proposition 6.1.**
1. *NS(S̃) = H²(S̃, Z), with torsion (Z/2)³; NS(S̃)/tors ≅ I_{1,7} (odd unimodular of signature (1, 7)); K is
   characteristic with K² = 2 and K^⊥ ≅ E₇(−1).*
2. *Under G', NS(S̃)⊗Q = V₀ ⊕ ⊕_T V_T (orthogonal), V₀ = ⟨K, E_1, …, E_t⟩, and for the seven 4-sets
   T ∈ W_L: dim V_T = 1 if T contains no collinear triple of the grid, 0 if it does (exactly t of them do).*
3. *For a 4-set T ∈ W_L without collinear triple, let M be a diagonal of the complete quadrilateral formed by
   its four lines (the line through l_a ∩ l_b and l_c ∩ l_e, {a, b, c, e} = T). Then π⁻¹(M) = M⁺ + M⁻, the two
   halves distinguished by the sign of √(∏_T l_c) (a square up to a constant on M), and with
   Δ_T = M⁺ − M⁻: K·Δ_T = E_i·Δ_T = 0, Δ_T² = −8, and r_T = Δ_T/2 = M⁺ − K + Σ_{nodes on M} E_i is integral.*
4. *Hence E_1, …, E_t and the 7 − t classes r_T are seven mutually orthogonal roots of K^⊥ ≅ E₇(−1); they
   span A₁(−1)⁷, of index 8 in K^⊥, and ZK ⊕ A₁(−1)⁷ has index 16 in NS/tors. In the rational basis
   (K, r_1, …, r_7) the form is diag(2, −2, …, −2).*

*Proof.* (1) p_g = q = 0 gives Pic = H²(S̃, Z) and ρ = b₂ = 8; H²(Z)_tors ≅ H₁ = (Z/2)³. The signature is
(K² − 2e)/3 = −6, so b⁺ = 1; the lattice is odd because an even unimodular lattice has signature ≡ 0 mod 8;
K is characteristic (Wu); K^⊥ is even, negative definite of rank 7 and determinant K² = 2, hence E₇(−1).
(2) V_χ for the character χ_T is the anti-invariant part of H² of a resolution of S̃/ker χ_T, which is
birational to the double plane z² = ∏_{c∈T} l_c. With four lines in general position it is a degree-2 del
Pezzo surface with six A1 points, b₂ = 8, invariant part of rank 7 (pull-back of P² blown up at the six
vertices); with three concurrent lines (D4 + 3A1) everything is invariant. The trivial character gives the
quotient P² blown up at the t triple points. Each collinear triple of A lies in exactly one complement of a
Fano line (three non-collinear points of a Fano plane miss exactly one line), and two of them never in the
same one, so t of the seven T contain a collinear triple; the dimensions add up to 1 + t + (7 − t) = 8.
(3) M meets the lines of T only at the two vertices, so ∏_T l_c restricted to M is a constant times a square
and π⁻¹(M) splits under χ_T. Over a vertex that is a double point of A there are two points of S, at each of
which M⁺ and M⁻ are smooth and cross transversally (local model x² = u, y² = v, M: u = αv, branches
x = ±√α y, opposite signs of xy); over a vertex that is a triple point (a third line of A \ T through it) the
four branches through the node separate on S̃, two in each half, each meeting E_i; elsewhere √(∏_T l_c) ≠ 0
separates the halves. So σ*π*M = M⁺ + M⁻ + 2Σ_{nodes on M} E_i ≡ 2K, M⁺·M⁻ = 2·#(double vertices) and
Δ_T² = (M⁺ + M⁻)² − 4M⁺·M⁻ = 8 − 8·#(nodes on M) − 8·#(double vertices) = −8 (the two vertices are the only
crossing points of M with T-lines, and every node on M is a vertex). Orthogonality: different eigenspaces of
a finite group of isometries. (4) Seven orthogonal roots in E₇ span A₁⁷ of determinant 2⁷, index 8. ∎
*(written proof, unrefereed.)*

**Dictionary.** X_A ⊂ P⁶ is canonically embedded (four quadrics: K_X = O(1)) and X_A → S is étale, so a
curve C ⊂ S̃ of genus 0 lifts to eight curves of degree K·C in P⁶. With C = (d/2)K + Σ_k c_k r_k (d = K·C,
c_k = −(C·r_k)/2), C² = d²/2 − 2Σ c_k² and p_a(C) = 1 + d²/4 + d/2 − Σ c_k². So a *smooth rational* curve of
canonical degree d has Σ_k (C·r_k)² = d² + 2d + 4, a smooth genus-one curve Σ_k (C·r_k)² = d² + 2d, and each
node or cusp lowers the sum by 4. (*Correction:* the first version printed (d + 2)² and d(d + 2), an
arithmetic slip; the formula p_a = 1 + d²/4 + d/2 − Σ c_k² above it was right. PART2 section 2.) Moreover C·E_i ≥ 0, and C·r_T = 0 unless the plane image Γ of C has
∏_T l_c = constant × square along it (T ∈ N(Γ)): otherwise the preimage of Γ in the double plane of T is
irreducible and invariant. This makes the task-4 enumeration a finite search over vectors in Z⁷ for each d,
once the glue (which half-sums of the r_k are integral, a [7, 3, 4] code) is identified from the classes of
the known curves. **Not done here** (Next, item 1). Consequence for `surfaces/picard`: for each of the 12–20
admissible L, the H_L-invariant part of NS(X̃_A)⊗Q has rank exactly 8 (H²(S̃, Q) = NS ⊗ Q since p_g = 0, and
H²(X̃)^{H_L} = H²(S̃) for an étale quotient): 12 to 20 independent checks of the rank computation, and
H²(X̃_A, Q) = ⊕_χ V_χ over the 64 characters of G gives the multiplicity of every 4-set character directly.

## 7. Literature (task 5)

Read at the primary texts:

- **Calabri, Mendes Lopes, Pardini**, "Involutions on numerical Campedelli surfaces", Tohoku Math. J. 60
  (2008) 1–22, arXiv:math/0511391, §5 Example 1: the numerical Campedelli surfaces with torsion Z₂³ have two
  descriptions, "as the quotient by a free Z₂³-action of the intersection of four quadrics in P⁶ (cf. [Mi],
  [Re1]) and as Z₂³-covers of P² branched on 7 lines (cf. [Ku])"; with lines D_g, L_i = O(2), under the
  assumptions "1) at most three of the D_g pass through the same point; 2) if D_{g1}, D_{g2}, D_{g3} pass through
  the same point, then g1 + g2 + g3 ≠ 0", "X has a rational double point of type A1 over P", "2K_X = ψ*(O(1))",
  K_X ample and "ψ is the bicanonical map of X". Proposition 5.1: every involution of such a surface lies in
  the Galois group of the bicanonical map. This is Proposition 1 (3)–(4) here; their conditions are exactly
  ours.
- **Mendes Lopes, Pardini, Reid**, "Campedelli surfaces with fundamental group of order 8", Geom. Dedicata 139
  (2009) 49–55, arXiv:0805.0006: an étale cover of degree 8 of a Campedelli surface is a complete intersection
  of four quadrics in P⁶ and is the universal cover (Cor. 1.2); for G = Z₂³ this is Miyaoka's Theorem B
  ("four linearly independent diagonal quadrics").
- **Alexeev, Pardini**, "Explicit compactifications of moduli spaces of Campedelli and Burniat surfaces",
  arXiv:0901.4431, §3.1: Definition 3.1 (Z₂³-covers branched on seven lines with canonical singularities; A1
  points exactly at triple points whose three labels generate G); the smooth ones form M⁰(3, 7)/GL(3, F₂); for
  general lines Aut(X) = G; over C they form a connected component of the moduli space.
- **Bauer, Catanese, Pignatelli**, survey arXiv:1004.2583 (2011), table of fundamental groups: π₁ = Z₂³ for
  numerical Campedelli surfaces is realised by [Cam32], [Rei], [Pet76], [Ino94], [Nai94]; the order of π₁^alg
  of a numerical Campedelli surface is at most 9.
- Cited through the above, not obtained: Campedelli 1932 (Atti Accad. Naz. Lincei), Miyaoka 1977 ("On numerical
  Campedelli surfaces"), Kulikov, Izv. Math. 68 (2004) 965–1008 (the seven-line construction, §4).

**Searched and not found** (web searches on 2026-12-03 for Campedelli surfaces together with rational points,
rational curves, elliptic curves, hyperbolicity, Lang's conjecture, Mordell; and the bibliographies of the
three papers above): no result on curves of genus ≤ 1, hyperbolicity, or rational points of (classical)
Campedelli surfaces. Our twist analysis appears to be new in this setting; the method itself is the standard
descent along an étale cover (Chevalley–Weil, as in Skorobogatov's "Torsors and rational points").

## Statements for Lean

All finite or elementary; none is formalised yet.

1. *Grid determinants.* For grid vectors (1, i, j), i, j ∈ {−1, 0, 1}, det ∈ {0, ±1, ±2, ±3, ±4}; det = 0 for
   exactly the 8 collinear triples, det = ±3 for exactly the 4 broken diagonals (`decide`).
2. *Lemma 1.1.* For a prime p ≥ 5 and primitive (m, S, D) ∈ Z³, if p divides three cell values then the three
   cells are collinear, and p divides at most three cell values (from 1).
3. *Admissible structures.* On each seven-cell configuration the number of Fano structures without a
   collinear triple as a line is 12, 14, 14, 16, 17, 16, 16, 20 (`7a`–`7h`); for each, every non-empty set of
   at most two cells, and every collinear triple, has non-zero label sum (the combinatorial core of
   Theorem 1); a broken diagonal is a Fano line of some admissible structure iff it lies in A.
4. *Lemma 3.2* (finite): for A = R₀ ∪ R₁ ∪ {e} with R₀, R₁ collinear triples, every admissible structure has a
   line through e meeting R₀ or R₁ in two cells.
5. *Theorem 1, p ≥ 5 part* (number theory, elementary): for admissible L and a primitive (m, S, D) whose
   W_L-products are squares, every cell value of A has even p-adic valuation for p ≥ 5.
6. The sporadic boards of section 5 (magic sums and the square classes of the seven cells), by `decide`/`norm_num`.

## Next

Ordered by expected value.

1. **Task 4 proper: the curve classification by the lattice.** Identify the glue of A₁⁷ ⊂ E₇ (which half-sums
   of the seven roots E_i, r_T are integral) from the classes of the census curves on S̃; then, for canonical
   degree d ≤ 6 (degree in P⁶ on X_A), enumerate the vectors (C·r_k) ∈ Z⁷ with Σ(C·r_k)² = d² + 2d + 4 − 4δ
   (genus 0) or d² + 2d − 4δ (genus 1), C·E_i ≥ 0, and decide each class from its plane image (degree and contacts are
   determined by C·E_i, C·r_T and K·C). This is the step that can turn the census into a theorem "all curves of
   genus ≤ 1 and degree ≤ d in P⁶". One agent, standard complexity; inputs here and in `search/low-degree/`.
2. **Brauer–Manin on the 19–41 locally soluble twists.** Galois acts on NS(S̄) by signs on the r_T (the halves
   M± are defined over Q(√c_T)); H¹(Q, Pic S̄) is therefore computable and may obstruct whole twists of S_A^L,
   leaving fewer Diophantine problems. Then descend to X_A^d.
3. **Ranks of the genus-1 lifts on locally soluble twists.** Every census genus-1 lift with a rational point
   on a locally soluble twist (eight found, section 5) is a torsor under y² = c·(product of its four branch
   forms, *keeping its content*); one is done (rank 1, conductor 576). Compute the rest (PARI `ellrank`,
   seconds each); a positive
   rank gives an infinite family of seven-entry boards in fixed classes, and their conductors show whether
   only 2 and 3 occur, as Theorem 1 suggests.
4. **Use Proposition 4 as a search filter.** A curve carrying infinitely many seven-square boards must have
   N ∩ E_{A∖Z(P₀)} in the kernel of the class vector of every crossing point P₀ it passes through; with the
   114 class vectors tabulated in `crossing_explain.json` this prunes incidence patterns before any genus
   computation (useful for the sextic and higher-degree censuses).
5. **Curves through the sporadic points.** For each sporadic non-degenerate point on a non-trivial twist
   (section 5), test the genus of the lifts of the curves of the low-degree census families through it (lines
   through one crossing point, conics through it with prescribed tangencies) *on that twist*; this is the
   twisted analogue of the test done on Bremner's point.
6. **The ramified exceptions.** Explain the conic 8m² − 8mS − 16S² − 9D² = 0 the way Lemma 3.2 explains Γ_A2,
   and decide whether every curve that descends to no S_A^L is forced by a two-row structure.
7. **Picard cross-check** (for `surfaces/picard`): the eigenspace dimensions of section 6 for all 64 characters.

## Reproduction

From the repository root, with the repository's `.venv` (sympy, numpy) and Sage 10.10; times measured on a
loaded machine. The scripts are exact unless marked numerics.

| command | output | time |
|---|---|---|
| `python seven/campedelli/campedelli.py` | admissible Fano structures per configuration | 1 s |
| `python seven/campedelli/reconcile.py` | `reconcile.json`: lift data, descent and twist of every known curve for every L | 35 s |
| `python seven/campedelli/verify_points.py 10 25` | Theorem 1 on curve points and on all points of height ≤ 25 | 25 s |
| `python seven/campedelli/local.py` | local images at 2, 3 and ∞ (sizes) | 10 s |
| `python seven/campedelli/twists.py` | `twists.json`, `twists.md`: Theorem 2 | 3 min |
| `cc -O2 -o twistsearch seven/campedelli/twistsearch.c -lm`, then `python seven/campedelli/searchtwists.py ./twistsearch 600` | `search_N600.json` | 9 min |
| `python seven/campedelli/curves_on_twists.py` | `curves_on_twists.json` | 5 min |
| `cd seven/campedelli && sage phi_twist.sage` | N and κ of the quartic Φ (section 4.3) | 1 min |
| `python seven/campedelli/summary.py` | `summary.md` (section 4.4) | 5 s |
| `python seven/campedelli/crossing_explain.py` | `crossing_explain.json` (Proposition 4) | 1 min |
| `python seven/campedelli/local_density.py 100000` | `local_density.json` (numerics) | 10 s |
| `gp -q seven/campedelli/rank7h.gp` | rank of one genus-1 lift (section 5) | 1 s |
