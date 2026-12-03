# Quotients, part 2: corrected census, seven-line K3 quotients, sign obstructions

*Corrected after the referee report `reviews/quotients-part2/REPORT.md`; continued in `PART3.md` (Mordell-Weil groups of the five fibrations, normal forms for all eight configurations).*

Track `quotients`, follow-up to `REPORT.md` (refereed in `reviews/quotients/REPORT.md`). Canonical configuration names from `surfaces/invariants/configurations.json` are used throughout. Status labels as in the attack's rules.

## Outcome

1. **Census corrected** (referee's defect 1): branch numbers are now counted on the normalisation (birational parameter w = x(2s), checked for every curve). Up to N(φ_0) + N(φ_1) <= 14 with all twists and <= 18 untwisted, the hits have the same nine plane images as before (lines, conics, the `7d` quartic of Theorem 7 and the `7d` quintic) and every curve over Q among them is obstructed; only two branch numbers changed (0 -> 3). Section 2.
2. **Seven-line K3 quotients of `7b`** (task 2): X_A -> Y is étale except over the eight 1/4(1,1) points of Y lying above the two plane crossings P1, P2 (four above each), and in the K3 model the remaining (Z/2)^2-cover is branched along the odd-multiplicity components of the fibres of the two line pencils over the plane values u = u_M, v = v_M (Proposition 11). For `7b` this gives five degree-four K3 quotients, explicit models for the Picard track, their fibrations (Euler number 24 each; Mordell-Weil rank <= 2 or <= 4) and Bremner's point on each (infinite order on fibres of rank 2 or 4). It also gives **normal forms of `7b`**: a seven-square board of type `7b` is the same as a rational pair (P, Q) with P, Q, 2-P, 2Q-1, P(Q-1)+1, 2(P-1)(Q-1)+1 all squares (Proposition 12), and a section of the K3 fibration with 2q(p)^2 - 1 a square would be a rational curve of boards over Q. Section 3.
3. **Sign obstructions explained** (task 5): constant-class obstructions are local (real for -1, -2; 2-adic for 2), Proposition 13; and the whole CM part of the Kummer family (φ_1/φ_0 in iQ, any torsion twist) carries no non-degenerate rational six-square point at all, Theorem 14 (a Galois argument). Corollary 15: within the census range no Kummer-family curve carries infinitely many seven-square boards on `7b`, `7d`, `7g`, `7a`. Section 4.
4. **Genus-one translates** (task 3): the chord/tangent identities of the addition law produce, besides the census curves, one new family: genus-one curves on `7g` over the plane quartic {(x(P), x(P + R0))}, x(R0) = -2, obstructed over Q by the class 2 (Proposition 16). Section 5.
5. **Searches in the normal form of `7b`** (sections 3.4-3.5): the K3 fibration has Mordell-Weil rank exactly 1 over Q(p) with primitive generator R1 (Gusić-Tadić at p = 11; refereed), so its sections over Q are the odd multiples of the degenerate section R1, with branch numbers 2 (degenerate), 6, 14 for the tested multiples; Bremner's point is on none of them; a census of 175,728 curves of bidegree (1,1) in the conic-parametrised model finds no non-degenerate curve with b <= 4. No candidate board.

## 1. Names

`names.py` computes the correspondence (output `names.txt`):

| REPORT.md | canonical | | Bremner | canonical | | Bremner | canonical |
|---|---|---|---|---|---|---|---|
| A1 (Bremner's) | `7b` | | I | `6m` | | IX | `6n` |
| A2 | `7d` | | II | `6k` | | X | `6f` |
| A3 | `7h` | | III (hexagon) | `6p` | | XI | `6b` |
| A4 | `7e` | | IV | `6a` | | XII | `6j` |
| A5 (hourglass) | `7f` | | V | `6o` | | XIII | `6d` |
| A6 | `7c` | | VI | `6c` | | XIV | `6i` |
| A7 | `7g` | | VII | `6h` | | XV | `6e` |
| A8 | `7a` | | VIII | `6g` | | XVI | `6l` |

The four configurations over Km(E x E) are `7b`, `7d`, `7g`, `7a` (over `6d` = XIII or `6k` = II), the two over the hexagon Kummer surface are `7h`, `7f` (over `6p` = III).

## 2. The Kummer census, corrected

**The defect.** The first census (`REPORT.md` §4.1 before correction) counted odd places on u = x(s). Every curve of the family, (X, X') = (μ_T0 x(2φ_0 s), μ_T1 x(2φ_1 s)), factors through w = x(2s), a quotient of P^1_u by the four translations by E[2]; at the places over w = 0, 1, -1 the ramification is even and the parity is lost. Lemma 6 needs the count on the normalisation of the plane curve.

**The fix.** `kummer_gauss.sage` now parametrises every curve by w, with X = μ_T0(R_φ0(w)), X' = μ_T1(R_φ1(w)) and R_φ(x(P)) = x(φP), checks for each curve that w -> (X, X') is birational onto the plane image (gcd of the two fibre polynomials at two rational test values; degree 1 in every case of every run), counts b on P^1_w exactly, and uses the actual seventh-cell factors of Proposition 4 (with the 1/2 for `7g`, `7a`; this changes square classes, not b). `census_hits.sage` selects the resultant factor that vanishes identically on the parametrisation (not at a test point), and decides the field of definition and the square classes on the birational parameter.

**Results** (computer algebra, exact; `kummer_gauss_N10.out`, `kummer_gauss_N14.out`, `kummer_gauss_N18_untwisted.out` and the matching `kummer_hits_*.out`):

| range | curves | b_A <= 4 | non-degenerate | configuration/equation pairs | new pairs |
|---|---:|---:|---:|---:|---:|
| N(φ_0) + N(φ_1) <= 10, 16 twists | 92 subgroups x 16 | 112 | 72 | 9 | — |
| N <= 14, 16 twists | 172 subgroups x 16 | 112 | 72 | 9 | none |
| N <= 18, untwisted | 284 subgroups | 20 | 10 | 5 | none |

So no curve with 11 <= N <= 14 (twisted) or 11 <= N <= 18 (untwisted) passes the test, and the nine configuration/equation pairs (eight distinct equations in the common progression chart: the two line rows share X + X' = 0) are those of the corrected table in `REPORT.md` §4.1: the line X + X' = 0 (`7b`: b = 4, `7d`: b = 3), the conics XX' = 1 (`7g`), XX' = -1 (`7a`), XX' - X + X' + 1 = 0 (`7b`), the two conjugate Q(i)-conics 2XX' ± i(X'^2 - 1) = 0 (`7b`), the quartic Γ_A2 (`7d`, b = 3, Theorem 7) and the quintic X(X'^2 + 1)^2 = 4X'(X'^2 - 1) (`7d`, b = 4). Every one of them that is defined over Q has a constant-class obstruction (-1, 2 or -2), i.e. a local obstruction (Proposition 13 below).

**Other counts in `REPORT.md` checked for the same shortcut:**
- The quintic's genus-one claim was computed by hand on its birational parameter X' (b = 4 at X' = 0, ±1, ∞): unaffected; the referee confirms 8 components of genus 1 over Q(i).
- Theorem 7 states b = 3 on the normalisation P^1_X: unaffected (the referee confirms 16 rational components over Q(i)).
- The obstruction table (`hits_obstruction.py`) uses birational parameters over Q: unaffected.
- "Exactly two curves pass besides lines and conics" was a consequence of the old census; it is now a consequence of the corrected one and holds as stated for N <= 14 (twisted), N <= 18 (untwisted).
- The b-values for Carlson's conic (`curve_checks.py`) use a birational parametrisation of the conic: unaffected. Cross-check: b = 2 for `7f` (the hourglass, Boyer's 7.I) means the preimage of the conic consists of 2^6/2 = 32 rational curves, exactly Michaud-Rodgers' 32 conics over Q(√3) on the hourglass surface (`literature/REPORT.md`, item 8 and section E); the same count holds for `7h`.
- The Bremner fibres (`bremner_fibres.sage`) and the catalogue do not use parametrisations: unaffected.

## 3. Seven-line K3 quotients of low degree

### 3.1 Structure

Let W be a character group of X_A with support all seven cells whose quotient Y_W is birationally K3 (`REPORT.md`, Lemma 3: two Q4 points P1, P2 on a cell line M of A). Write a1, a2 for the other lines of A through P1, b1, b2 for those through P2, c1, c2 for the remaining two.

**Proposition 11.** *(a) X_A -> Y_W is étale over Y_W minus the points above the crossing points p with dim W_p < (number of lines of A through p); for the degree-four quotients of `7b` these are exactly P1 and P2 (`sevenline_k3_7b.txt`). (b) If r = 4, the remaining characters are spanned modulo W by {M, a1} and {M, b1}, and in coordinates u (the pencil at P1) and v (the pencil at P2)*
    l_M / l_a1 = κ (u - u_M)/(u - α1),     l_M / l_b1 = κ' (v - v_M)/(v - β1)
*(κ, κ' constants). So the function field of X_A is that of Y_W with the square roots of g1 = l_M/l_a1 and g2 = l_M/l_b1 adjoined. (c) Let C ⊂ Y_W be an irreducible curve, not contained in the zero or polar locus of g1 or g2, with normalisation Ĉ. Then the components of the normalised pullback of C to X_A have genus given by Lemma 6, with b = the number of points of Ĉ at which g1|Ĉ or g2|Ĉ has odd order; all such points lie above P1 or P2. A curve on which g1 or g2 restricts to zero or is undefined has no square class of that radicand; its lift must be computed from the local inertia of the normalised map (for instance, from the cell values on a model where they are defined).*

*Proof.* (a) Every cell line lies in the support of W, so its inertia element σ_c is non-trivial on W, i.e. not in the subgroup H = W^⊥ fixing Y_W; the inertia group of X_A along the ramification curve over l_c is ⟨σ_c⟩, which meets H trivially, so X_A -> Y_W is unramified in codimension one. At a crossing point p the inertia group of X_A is spanned by the σ_c of the lines through p and meets H trivially iff these σ_c stay independent on W, i.e. iff dim W_p equals the number of lines. (b) {M, a1} and {M, b1} are even subsets of A; they are not in W because W_P2 (resp. W_P1) consists of the even subsets of {M, b1, b2} (resp. {M, a1, a2}), and their sum {a1, b1} is not in W for the same reason; with dim W = 4 they span the complement. With l1(u) = a1 + u a2 and l2(v) = b1 + v b2, every cell is the bilinear form det(c, l1(u), l2(v)); for c through P1 it factors as (u - u_c)(v - v_M) times a constant, for c through P2 as (u - u_M)(v - v_c). (c) Lemma 6 for the (Z/2)^2-cover; by (a) the orders of g1, g2 on Ĉ are even except above P1, P2. ∎ *(written proof; refereed with the curve/model qualification now included, `reviews/quotients-part2/REPORT.md` §1)*

Three loci should be kept apart: the two plane crossings P1, P2; the eight points of type Q4 = 1/4(1,1) on the normal quotient Y_W above them (four above each); and the divisorial branch locus on the minimal K3 model. In the K3 model Y_min (blow up P1, P2, contract the strict transform of M, so that the base becomes P^1_u x P^1_v, then take the normalised (Z/2)^4-cover branched along u = α1, α2, v = β1, β2 and the two (1,1)-curves of c1, c2), the points above P1 and P2 become curves over the exceptional lines E1 = {v = v_M} and E2 = {u = u_M}. The pencil maps φ_u, φ_v (lines through P1, P2) have Stein bases that are double covers of P^1_u, P^1_v (for φ_u the conic w^2 = -u, since the character {a1, a2} lies in W), so each plane-pencil value u = u_M, v = v_M splits into two values on the Stein base (one degree-two base divisor per pencil, defined over Q in the five models). So **the remaining (Z/2)^2-cover X_A -> Y_min is branched along the odd-multiplicity components of the fibres of φ_u over the two points above u = u_M and of φ_v over the two points above v = v_M**; the poles at infinity in the normal-form coordinates have even order. Consequences:

- A curve of Y_min contained in a fibre of φ_u or φ_v lies over a line through P1 or P2; these are the lines of the low-degree census (all obstructed over Q, `surfaces/invariants/REPORT.md`, section 7).
- A pencil of genus-one curves of Y_min lifts to genus one only if both branch divisors are vertical for it; this is the Y_min-side form of the absence of genus-one pencils on X_A (which holds by `REPORT.md`; the Y_min argument is not needed for it).
- A section σ of φ_u meets each of the two fibres of φ_u above u = u_M once, so g1 has exactly two odd points on σ (the two forced branch points), and **b(σ) = 2 + #{points of σ off this pair at which g2 has odd order}**. Sections with at most two such points lift to curves of genus <= 1; sections with none lift to rational curves.

### 3.2 The five degree-four seven-line K3 quotients of `7b`

`sevenline_k3.py` (output `sevenline_k3_7b.txt`) lists, in Bremner's coordinates, the seven-line K3 quotients of `7b` with deg(X_A -> Y) <= 8: five of degree 4 (r = 4, one for each pair of collinear triples of `7b` sharing a cell line M) and 30 classes of degree 8 (r = 3, each ramified also over two crossings of type A1 or A3), plus 4 Enriques classes of degree 8 (an earlier version of this file said 8 classes, read from a truncated output file). The seven-line Enriques quotients have degree >= 8 for every configuration (`REPORT.md` §2.2). For the five degree-four ones, `sevenline_models.py` writes explicit models (`sevenline_models.txt`, machine-readable `sevenline_models.json` for the Picard track): all cells as bilinear forms in (u, v), the four equations y_T^2 = f_T of Y over P^1_u x P^1_v, and the two remaining functions g1, g2. `sevenline_fibration.sage` (output `sevenline_fibration.out`) gives the fibration φ_u of each (lines through P1; base the conic w^2 = -u; Jacobian up to isogeny from the quotient double cover y^2 = l_b1 l_b2 l_c1 l_c2):

| case | M | P1 (triple) | P2 (triple) | singular fibres of φ_u | Σ(m_v - 1) | geometric MW rank of φ_u | fibre through Bremner: rank, Bremner's point |
|---|---|---|---|---|---:|---|---|
| 1 | m+S-D | (1:0:1) column j = -1 | (1:-1:0) row i = 1 | 4 I4, 4 I2 | 16 | ρ(Y) - 18 = 1 | 2, infinite order |
| 2 | m | (0:1:-1) diagonal | (0:1:0) row i = 0 | 2 I4, 8 I2 | 14 | ρ(Y) - 16 = 2 | 4, infinite order |
| 3 | m-D | (1:0:1) | (0:1:0) | 4 I4, 4 I2 | 16 | 1 | 2, infinite order |
| 4 | m-S-D | (1:0:1) | (0:1:-1) | 4 I4, 4 I2 | 16 | 2 | 2, infinite order |
| 5 | m+S+D | (0:1:-1) | (1:-1:0) | 2 I4, 8 I2 | 14 | 2 | 4, infinite order |

(Euler number 24 in all five cases; computer algebra, exact; ranks of the Bremner fibres by PARI `ellrank` with matching bounds.) In every case Bremner's point lies on the fibre over the line through P1 and P_Br, where it has infinite order; the remaining square roots g1, g2 are squares at P_Br (they must be: P_Br lies on X_7b), and the fibre itself lifts to X_7b with genus 5 (the line through a triple point and Bremner's point, `prior/squares/REPORT.md` A2). By the refereed Picard numbers (`reviews/picard-k3`) ρ(Y) = 19, 18, 19, 20, 18 in cases 1-5 (ρ of `6h`, `6e`, `6f`, `6d`, `6g`), so the geometric ranks of φ_u are exactly 1, 2, 1, 2, 2; the Mordell-Weil groups over Q(w) are determined in `PART3.md`, section 1.

### 3.3 A normal form for `7b`

Case 1 of section 3.2 (M = m+S-D, P1 = (1:0:1), P2 = (1:-1:0)) gives the simplest model. With P = -u, Q = -v the seven cells of `7b` (Bremner's coordinates) are, up to one common factor,

    m-S-D = P(2Q-1),  m-D = 2Q-1,  m = P(Q-1)+1,  m+D = 2(P-1)(Q-1)+1,
    m+S-D = (2-P)(2Q-1),  m+S = Q(2-P),  m+S+D = 2-P.

**Proposition 12 (normal form of `7b`).** *Rational plane boards (m : S : D) of `7b`, up to common scaling, with D·(m+S+D)·(m-D) ≠ 0 and all seven cells squares correspond bijectively to rational pairs (P, Q) with Q ≠ 1 and*
    P,  Q,  2 - P,  2Q - 1,  F1 = P(Q-1) + 1,  F2 = 2(P-1)(Q-1) + 1
*all squares, by P = (m-S-D)/(m-D), Q = (m+S)/(m+S+D) and the inverse m = 1 + P(Q-1), S = (1-P)(2Q-1), D = (1-Q)(2-P) (D ≠ 0 is Q ≠ 1; P = Q = 1 satisfies the six square conditions but is the degenerate line D = 0). Points of X_7b also record the signs of the roots: above a board there are 2^6 projective root points, recovered on the chart from the signed roots p, t1, q, t2, r, s of the six functions. Non-degeneracy needs, in addition, the 17 zero and coincidence lines removed. Bremner's square is P = (289/205)^2, Q = (373/527)^2 (then 2 - P = (23/205)^2, 2Q - 1 = (23/527)^2, F1 = (115/1271)^2, F2 = (2599/21607)^2). Over Q, X_7b is birational to the bidouble cover of P^1_a x P^1_b given by sqrt(F1), sqrt(F2) with P = p(a)^2, Q = q(b)^2, p(a) = (a^2 - 2a - 1)/(a^2 + 1), q(b) = (b^2 - 2b + 2)/(b^2 - 2) (parametrisations of p^2 + t1^2 = 2 and 2q^2 - t2^2 = 1, with inverses a = (t1 - p)/(2 - p - t1), b = 2(q - t2)/(2q - t2 - 1)), and the seven-line K3 quotient Y is r^2 = p^2 q^2 + 1 - p^2, s^2 = 2(p^2-1) q^2 + 3 - 2p^2.* *(computer algebra, exact (`normal_form_7b.py` checks the identification against Bremner's board, all seven ratios equal); the reduction is a written argument: (m-S-D)/(m-D) = P, (m+S)/(m+S+D) = Q, (m+S-D)/(m-D) = 2 - P, so these are squares, hence so is the scaling factor (m+S+D)/(2-P), hence all six. Refereed with the scaling, sign and Q ≠ 1 qualifications now included, `reviews/quotients-part2/REPORT.md` §2.)*

In this form the two remaining square roots of Proposition 11 are sqrt(2 - p^2) and sqrt(2q^2 - 1), and the fibration φ_u is the projection to p: its fibre D_p : r^2 = a T + b, s^2 = c T + d, q^2 = T (a = p^2, b = 1 - p^2, c = 2(p^2-1), d = 3 - 2p^2) maps to E_p : y^2 = T(aT + b)(cT + d) by (q, r, s) -> (q^2, qrs). D_p has the section q = r = s = 1 (it lies over the degenerate line D = 0), whose image is R1 = (T = 1); D_p(K) maps onto the coset R1 + 2E(K) (K = Q(p)), so the sections of D_p are q = sqrt(T(R)) with R = R1 + 2S, S in E(K). E is the Jacobian of D_p. The discriminant of E is 64 (p^2-1)^4 p^4 (2p^2-3)^2 (p^2-2)^2 up to a constant: four I4 fibres (p = 0, ±1, ∞) and four I2 (p^2 = 3/2, p^2 = 2), so the Mordell-Weil rank over C(p) is ρ(Y) - 18 <= 2. **Lift criterion:** a section p -> q(p) lifts to X_7b with branch number b = 2 + #(points of odd order of 2q(p)^2 - 1 away from p^2 = 2) (the 2 comes from 2 - p^2); over Q the lift is the curve t1^2 = 2 - p^2, t2^2 = 2q(p)^2 - 1. A section with 2q(p)^2 - 1 a square in Q(p) would therefore give a rational curve on X_7b over Q with infinitely many rational points (the conic t1^2 = 2 - p^2 has the point (1, 1)).

The other four degree-four quotients give analogous normal forms (same reduction, `sevenline_models.txt`; each checked on Bremner's square with exact rationals). In shifted variables:

| case | conditions (all squares) | Bremner's square |
|---|---|---|
| 1 (x = P - 1, y = Q - 1) | 1 + x, 1 - x, 1 + y, 1 + 2y, 1 + y + xy, 1 + 2xy | x = 41496/42025, y = -138600/277729 |
| 2 | P, Q, 2(P+1), 2(Q+1), 2(PQ - P + 2Q), PQ - P + 3Q + 1 | P = (17/31)^2, Q = (41/113)^2 |
| 5 (x = 1 - P, y = 1 - Q) | 1 - x, 1 + x, 1 - y, 1 + y, 1 - xy, 1 + 2y + xy | P = (17/25)^2, Q = (23/373)^2 |

(In case 1, x = P - 1 = -S/(m - D) and y = Q - 1 = -D/(m + S + D); for Bremner's square x = 41496/205^2, y = -138600/527^2.) These are birational models of the same surface X_7b, adapted to different pairs of triple points.

### 3.4 Sections of the normal-form fibration

(`y7b_sections.py`, exact; `y7b_fibration.sage` for the search and the ranks.)

- R1 = (ac, ac) is the image of the degenerate section q = 1 (the line D = 0). The points with 2q^2 - 1 = 0 give the section Z0 = (p^2(p^2-1), p^2(p^2-1)(2-p^2)) (T = 1/2) of E, and **R1 + Z0 = (2(p^2-1)^2, 0) is 2-torsion**, so Z0 = -R1 + T2. Z0 is a section of E, not of D_p: q^2 = 1/2 has no rational q-section above it.
- R1 has infinite order over Q(p): its specialisation at p0 = 289/205 has canonical height 2.456... > 0 (`bremner_normal_form.py`), and specialisation is a homomorphism. So the Mordell-Weil rank over Q(p) is at least 1. (ρ(Y) = 19 by the refereed Picard computation, `reviews/picard-k3`: ρ(Y) = ρ(`6h`).) (E has full 2-torsion and no 4-torsion over Q(p): no 2-torsion point is divisible by 2, since the differences of the roots 0, 2(p^2-1)^2, p^2(2p^2-3) involve the non-squares 2(p^2-1)^2, 2 - p^2, p^2(2p^2-3).)
- The sections R1 + 2S with S in Z R1 are q^2 = T((2n+1)R1). For 3R1: q = (p^2 + 3)/(p^2 - 9), non-degenerate, and 2q^2 - 1 = (p^4 + 30p^2 - 63)/(p^2-9)^2 has four odd roots: b = 6, so its lift to X_7b has genus > 1. For 5R1: b = 14. (The sign of a multiple does not change q^2; the branch numbers are computed for the tested multiples ±R1, ±3R1, ±5R1 only, plus 7R1: b = 26 in `PART3.md`.)

- Relation to the marks model (`seven/marks/REPORT.md`, Theorem 4.4): there the known board is shown to lie on no curve of genus <= 1 with constant D-class; the sections of the normal-form fibration below have varying class, and for them the following holds.
- Bremner's point (case 1) is the point R0 with T = (373/527)^2 on the fibre p0 = 289/205, of rank 2; R0 and R1(p0) are independent (height determinant 21.07..., `bremner_normal_form.py`), so Bremner's point lies on no section of the family (2n+1)R1 (computer algebra, PARI). Since the rank over Q(p) is exactly 1 (section 3.5), this covers every section over Q; the referee's certificate (reductions at 11 and 29 to order-3 points, relations R0 = -R1 and R0 = R1) makes the independence exact.
- Case 5 (`y7b_case5.py`, `y7b_case5.out`; geometric Mordell-Weil rank 2, Bremner's fibre has rank 4): Y is r^2 = (1 - p^2) q^2 + p^2, s^2 = (p^2 - 3) q^2 + 4 - p^2 and X_7b = Y(sqrt(2 - p^2), sqrt(2 - q^2)); the degenerate section q = 1 (again over D = 0) gives R1; 3R1 has b = 10, 5R1 much larger; a search over points with polynomial x of degree <= 4 finds only ±R1 + torsion.

### 3.5 The Mordell-Weil group over Q(p) (case 1) and the (1,1)-census

`y7b_fibration.sage` (output `y7b_fibration.out`):
- A search over integral points with x a polynomial of degree <= 4 and coefficients in [-3, 3] finds exactly R1 (x = 2p^2(p^2-1)) and Z0 (x = p^2(p^2-1)), up to sign.
- Ranks of the specialisations E_{p0}(Q) (PARI `ellrank`, matching bounds): p0 = 3: 0; p0 = 7/2 and 7: 1; p0 = 5, 11/3, 13/4: 2; p0 = 11: 1. Since R1 has infinite order over Q(p), the specialisation at p0 = 3 is not injective. **The rank over Q(p) is exactly 1**: by the Gusić-Tadić criterion for full 2-torsion (arXiv:1409.7189, Theorem 1.1) the specialisation at p0 = 11 is injective, since the possible square-free factors of the root differences, 2, p, p - 1, p + 1, 2p^2 - 3, p^2 - 2, specialise to the classes 2, 11, 10, 3, 239, 119, which are independent (valuations at 2, 11, 5, 3, 239, 7); PARI gives rank bounds 1..1 at p0 = 11. (The criterion fails at p0 = 7: 2(p + 1) specialises to 16.) **R1 is primitive**: by the Shioda height formula h(R1) = 4 - (1 + 3/4 + 3/4 + 1) = 1/2, the minimum for this configuration of fibres. *(written proof with computer-algebra certificate; independently refereed, `reviews/quotients-part2/REPORT.md` §3.)*
- So the sections of the fibration over Q are R1 + 2E(Q(p)) = {(2n+1)R1} up to torsion, q_n = sqrt(T((2n+1)R1)): n = 0 is the degenerate line D = 0, n = 1 and n = 2 have b = 6 and b = 14 (section 3.4). So **on this fibration no section over Q with |2n+1| <= 5 gives a curve of genus <= 1 on X_7b except the degenerate one** (computer algebra; for larger multiples b is not bounded by any argument here).
- Over the algebraic closure the rank is ρ(Y) - 18 = 1 (Shioda-Tate with the refereed ρ(Y) = 19), so there is no second generator over any number field.

**The (1,1)-census in the (a, b)-model of Proposition 12** (`normal_form_7b.py 12`, output `normal_form_7b_B12.out`; exact, python-flint). All 175,728 curves b = (k a + l)/(m a + n) with integer coefficients of absolute value <= 12 (up to sign and common factor): the branch number of the bidouble cover restricted to the curve is 16 for 175,424 of them, 12 for 180, 8 for 120 and 4 for 4; the four with b = 4 all lie over the coincidence line S + D = 0 (repeated entries; in the chart S + D = 1 - PQ). So **no non-degenerate curve of bidegree (1,1) in this range lifts to genus <= 1 on X_7b**. On each graph the plane map has coordinates of degree at most 8 in a, so the plane images have degree at most 8, through the two triple points P1, P2 with high multiplicity; the search is a sample of that range, not a classification. *(Independently reproduced, `reviews/quotients-part2/check_census.py`.)*

## 4. The sign obstructions (task 5)

Every curve over Q found so far with a lift of genus <= 1 carries a constant-class obstruction: an even product of cells is c times a square with c in {-1, 2, -2} (`hits_obstruction.py`, section 2). Two uniform statements explain this.

**Proposition 13 (constant classes are local obstructions).** *Let Γ be a curve over Q and suppose an even product of cells restricts to c·h^2 on Γ with h in Q(Γ) and c in Q^* not a square. Then for every place v of Q at which c is not a square in Q_v, no Q_v-point of Γ outside the zeros and poles of h and of the cells lifts to a Q_v-point of X_A; for c < 0 this includes the real place, i.e. the lift has no real points with non-zero entries, and in particular the positive non-degenerate locus is empty on it.* *(written proof, unrefereed: at a point of the lift all cells are λ times squares for one λ, so an even product of them is a square.)*

So the obstructions found are not Brauer-Manin obstructions but plain local ones: real for c = -1, -2 (no real point with all seven entries of one sign) and 2-adic for c = 2.

**Theorem 14 (Galois obstruction for the CM part of the Kummer family).** *Let B = `6d` or `6k` and let Γ be the plane image of a translate Z_0 + t of an elliptic subgroup Z_0 = {(φ_0 s, φ_1 s)} of E x E (Proposition 4), with φ_1/φ_0 in iQ^* and t torsion. Then every rational point of X_B lying over Γ is degenerate (D = 0 for `6d`, S = 0 for `6k`). In particular no such curve carries a non-degenerate rational six-square board, let alone a seven-square one, for any of `7b`, `7d`, `7g`, `7a`, and for any 2-torsion twist.*

*Proof.* A rational point of X_B over (X, X') with d ≠ 0 is a pair (Q, Q') of rational points of E_d with x(2Q) = dX, x(2Q') = dX' (Proposition 4); over the algebraic closure E_d ≅ E, and the CM [i] of E_d is defined over Q(i) with c∘[i] = [-i]∘c for complex conjugation c. The preimage of Γ in E_d x E_d consists of curves {(ε_0 n_0 s + a, ε_1 i n_1 s + b)} with n_0, n_1 in Z, ε_j = ±1 and a, b torsion. If (Q, Q') = (ε_0 n_0 s + a, ε_1 i n_1 s + b) is rational, applying c gives n_0 (s - c(s)) and n_1 (s + c(s)) torsion, hence 2s and then s torsion, so Q, Q' are rational torsion points of E_d, i.e. lie in E_d[2], and x(2Q) = ∞: D = 0. ∎ *(written proof, unrefereed.)*

For `7b` this covers every curve of the census that is defined over Q (section 2): the line X + X' = 0 and the conic XX' - X + X' + 1 = 0 have φ_1/φ_0 = i; the remaining hits for `7b` are conics defined over Q(i) only, which have finitely many rational points. Together with the census this gives:

**Corollary 15.** *For each of `7b`, `7d`, `7g`, `7a` and every curve Γ of the Kummer family (plane images of translates of elliptic subgroups, Proposition 4) with N(φ_0) + N(φ_1) <= 14 (all 2-torsion twists) or <= 18 (untwisted), Γ carries only finitely many non-degenerate rational seven-square boards.* *Proof.* If φ_1/φ_0 is not in Q ∪ iQ, Γ is not defined over Q: complex conjugation sends Z_0 to the subgroup of (conj φ_0 : conj φ_1), whose image differs from that of Z_0 (images of subgroups coincide only up to (±1, ±1)), so Γ(Q) ⊂ Γ ∩ conj(Γ) is finite. If φ_1/φ_0 is in iQ^*, Theorem 14. If φ_1/φ_0 is in Q, the census (`kummer_gauss_N14.out`, `kummer_gauss_N18_untwisted.out`) shows that in the stated range the lift has b >= 5, hence genus >= 2 and Faltings applies, except on degenerate curves and on one curve: the conic XX' = -1 for `7a` (a 2-torsion twist of the diagonal), on which X X' is -1 times a square, which excludes rational boards (Proposition 13, real place). ∎ *(computer algebra for the census, written proof otherwise; unrefereed. The bound on the norm is essential: beyond it only the case φ_1/φ_0 in Q is open.)*

## 5. Genus-one translates (task 3)

On Km(E x E) the genus-one curves are the images of non-symmetric translates Z_0 + t; their lift to a seven-square surface has genus one iff the seventh cell has only double zeros on the translate (b = 0). For a generic translate the seventh cell has 8(N(φ_0) + N(φ_1)) zeros on E, and t moves in a one-dimensional family, so solutions are expected only from identities. The chord and tangent identities of the addition law supply the following: x(P1) + x(P2) + x(P3) is the square of the chord slope when P1 + P2 + P3 = 0. Matching coefficients with the seventh cells of Proposition 4:

- `7a` ((X + X')/2): needs x(P3) = 0, i.e. P3 = (0,0) torsion: the symmetric conic XX' = -1 of the census;
- `7d` (2X - X'): the tangent case P1 = P2 with x(iP3) = -x(P3): the quartic of Theorem 7;
- `7b` (2X - X' - 1): no three-term chord or tangent identity matches; a four-term identity would be needed, and none was found;
- `7g` ((X + X')/2 - 1): needs x(P3) = -2, i.e. P3 = R0 = (-2, sqrt(-6)), a point of infinite order: a genuinely non-symmetric family.

**Proposition 16 (genus-one curves on X_7g).** *Let R0 = (-2, sqrt(-6)) on E : y^2 = x^3 - x. The plane curve Γ_7g = {(X, X') = (x(P), x(P + R0)) : P in E} (X = (m+D)/S, X' = (m-D)/S) is defined over Q, of geometric genus one, and its preimage in X_7g consists of curves of genus one (b = 0). No rational point of these curves is a board with seven non-zero rational squares: at such a point the six column cells are S κ times squares for one κ, so P and P + R0 are rational on E^(κ) : κ y^2 = x^3 - x, hence so is R0, which forces κ ≡ -6; the chord identity on E^(κ) gives X + X' - 2 = κ μ^2 (μ the slope), so the seventh cell m - S = S((X + X')/2 - 1) is 2 S κ times a square, and 2 would be a square. The obstruction is local at 2 (and at every prime p ≡ ±3 mod 8).* *(computer algebra for the identity x(P) + x(P + R0) - 2 = μ^2 in k(E) (`translate_7g.sage`); the rest is a written proof, unrefereed.)* Γ_7g is defined over Q because P -> -P exchanges R0 and -R0; its equation (from the symmetrised addition law, `translate_7g.out`) is (X + 2)^2 X'^2 + 4(X - 2)(X + 1/2) X' + 4(X - 1/2)^2 = 0, of bidegree (2, 2) in (X, X') = ((m+D)/S, (m-D)/S).

So the chord/tangent identities produce, for the four configurations over Km(E x E), the census curves of `7a` and `7d` and the genus-one family on `7g`, and every one of them is locally obstructed over Q. No completeness is claimed for arbitrary translates. The obstruction of Proposition 16 can be read directly over Q from the affine identity (x - 1) x (x + 1)(x + z - 2)/2 = 2 (3w(w - 1)/(x + 2))^2, with x = X, z = X', w = ((x + 2)^2 z + (x - 2)(2x + 1))/12 and w^2 = -(x^3 - x)/6 (referee's form, `reviews/quotients-part2/REPORT.md` §6). For the hexagon Kummer surface (`7h`, `7f`) the analogous identities live on E_0 : y^2 = x^3 + 1 with the order-3 automorphism; making them explicit needs the Kummer map of J(y^2 = x^6 - 1) (Next).

## 6. Statements for Lean

1. Normal form of `7b` (Proposition 12): with (m, S, D) the point l1(u) x l2(v), l1 = (m-S-D) + u (m-D), l2 = (m+S) + v (m+S+D), the seven cells are the bilinear forms printed in `sevenline_models.txt` (case 1); with P = -u, Q = -v they equal the expressions of section 3.3 up to the common factor. A polynomial identity in (u, v), plus the integer check that Bremner's (P, Q) = ((289/205)^2, (373/527)^2) makes P, Q, 2 - P, 2Q - 1, F1, F2 the squares listed.
2. Proposition 16's identity: for points of y^2 = x^3 - x, x1 + x2 + x3 = λ^2 on a chord, specialised to x3 = -2; after clearing denominators a polynomial identity in the coordinates of P and R0 with R0 = (-2, r), r^2 = -6.
3. The Galois step of Theorem 14 is short but uses the Mordell-Weil group of the congruent-number curves over Q (torsion (Z/2)^2), which Mathlib does not have; state it with that as a named hypothesis.
4. The census itself (finite, exact) is heavy for `decide`; a certificate format (for each hit, the factorisations of the odd parts) is the realistic route.

## 7. Next

Ordered by expected value:
1. **Sections of the normal-form fibration of `7b` with 2q(p)^2 - 1 a square** (section 3.3): a single one, non-degenerate and over Q, is a rational curve on X_7b with infinitely many seven-square boards. Needs Mordell-Weil generators over Q(p) (rank <= 2 geometrically) or over a quadratic extension; then the condition is a finite check per section and a height bound. The Picard track can fix ρ(Y) from `sevenline_models.json`.
2. **Cases 2 and 5 of section 3.2** (Mordell-Weil rank up to 4; Bremner's fibre has rank 4 there): the same normal-form treatment; more sections, so more chances for the square condition.
3. **Larger census in the (a, b)-model** of Proposition 12: bidegrees (1,2), (2,2) and coefficient bounds beyond 12; these are plane curves of high degree through the two Q4 points that no plane census reaches.
4. **Hexagon identities** for `7h`, `7f`: the Kummer map of J(y^2 = x^6 - 1) made explicit through its bielliptic quotients, then the identity mechanism of section 5 with the order-3 automorphism of E_0.
5. **Degree-8 seven-line K3 quotients of `7b`** (30 classes, ramified also over A1/A3 points) and the seven-line K3s of the other configurations, with the same structure theorem.

## 8. Reproduction

Python scripts use the repository's `.venv`; Sage scripts SageMath 10.10. Long jobs were run through the attack's job limiter.

| Command | Output | Time |
|---|---|---|
| `python names.py` | `names.txt` | < 1 s |
| `sage kummer_gauss.sage 10 all` / `14 all` / `18 none` | `kummer_gauss_N10.out`, `_N14.out`, `_N18_untwisted.out` | 93 s / 159 s / 27 s CPU |
| `sage census_hits.sage kummer_gauss_N10.out` (and N14, N18) | `kummer_hits_N10.out`, `_N14.out`, `_N18_untwisted.out` | about 1 min each |
| `python sevenline_k3.py` | `sevenline_k3_7b.txt` | 5 s |
| `python sevenline_models.py` | `sevenline_models.txt`, `sevenline_models.json` | 10 s |
| `sage sevenline_fibration.sage` | `sevenline_fibration.out` | 1 min |
| `python normal_form_7b.py 12` | `normal_form_7b_B12.out` | about 90 s |
| `sage y7b_fibration.sage 3` | `y7b_fibration.out` | about 5 min |
| `python y7b_sections.py`, `python y7b_case5.py`, `python bremner_normal_form.py` | `y7b_sections.out`, `y7b_case5.out`, `bremner_normal_form.out` | 10 s, 40 s, 2 s |
| `sage translate_7g.sage` | `translate_7g.out` | 20 s (run on the second machine) |
