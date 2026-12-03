# Quotients of the seven-square surfaces

Track `quotients` (Stage II part 2, feeding Stage III). Status labels as in the attack's rules; "computer algebra" means exact computation by the scripts in this folder.

## Outcome

1. **Complete catalogue of the quotients** of the eight seven-square surfaces X_A, with exact singularities, invariants and Kodaira classification for every one of the 2,825 subgroups per configuration (before taking the stabiliser quotient) (computer algebra, with Noether's formula as an independent check of every row; the local analysis is a written proof, unrefereed). Besides the expected K3 towers over the six-square surfaces there are quotients nobody listed so far: **K3 and Enriques surfaces branched along all seven lines** (seven-line K3 quotients with character rank up to 4, i.e. X_A -> Y of degree 4; seven-line Enriques quotients with rank at most 3, degree at least 8), properly elliptic quotients, and for every configuration a **numerical Campedelli surface** (p_g = 0, K^2 = 2) of which X_A is the étale (Z/2)^3 universal cover.
2. **Kummer structure.** Exactly two kinds of six-square configurations carry a Kummer structure that makes rational curves explicit: the hexagon (Bremner's III; six lines tangent to one of Carlson's two conics; X_III is birationally the Kummer surface of a genus-2 Jacobian isogenous to the square of the CM curve with j = 0), and the two configurations with two parallel full progressions (II and XIII), where **X_B is birationally Km(E x E), E: y^2 = x^3 - x**, explicitly. Half of the seven-square configurations, **including Bremner's**, are double covers of Km(E x E); two (A3, A5) are double covers of the hexagon Kummer surface, and Carlson's conic lifts to rational curves on them.
3. **Pull-back test (exact criterion, Lemma 6) applied to the infinite family of rational curves of Km(E x E)** coming from elliptic subgroups (all 92 with N(φ_0) + N(φ_1) <= 10, each with all 16 two-torsion twists; corrected after the referee's report, see Section 4.1): besides lines and conics, exactly two plane curves have preimages of genus <= 1 on a seven-square surface, both for `7d` (A2): a plane quartic whose preimage consists of **rational curves** (Theorem 7: a non-degenerate rational curve on X_7d, seven Gaussian squares) and a plane quintic with genus-1 preimage. **None of them, and none of the lines and conics found, carries a rational board**: each has an exact constant-class obstruction (a product of two cells is -1, 2 or -2 times a square). In this range all other curves have b_A >= 5.
4. **Bremner's point.** On X_XIII = Km(E x E) it is the pair of the two generators of E_D(Q) (D = 138600, rank 2): it lies on no rational curve of the Kummer family and on no section of the two line fibrations. On the 16 pencils through the four triple points of its configuration it is always of infinite order on its fibre (fibres of rank 2 or 3); on the double sextics 7 of these pencils have geometric Mordell-Weil rank 0, so there it lies on no section at all.
5. **Obstructions.** X_A admits no fibration over a curve of positive genus and no fibration over a hyperbolic or Euclidean orbifold curve (q = 0, simply connected); restrictions on low-genus curves therefore cannot come from fibrations of X_A itself.

## 1. Setting and notation

Cell (i, j), i, j in {-1, 0, 1}, carries the form l = m + iS + jD; the board layout is the one of the repository README. In the dual plane the cells are the grid points (1 : i : j); three cell lines are concurrent iff the grid points are collinear. The arrangement of the nine lines has 8 triple points and 12 double points (`arrangement.py` recomputes them).

A seven-cell set A is the complement of a released pair. Up to the eight symmetries of the board there are 8 of them. We number them as `catalogue.py` does (sorted by a canonical bitmask); the released pair is given in our coordinates and the board picture shows the seven squares (`#`) row by row.

| Name | Released pair | Board (rows) | Collinear triples in A | Six-square subconfigurations X_B (Bremner's labels; B = A minus the named cell) |
|---|---|---|---:|---|
| A1 | m+S, m+S+D | `.##/###/#.#` | 4 | VII, XI, VIII, X, XV, IV, XIII |
| A2 | m+S-D, m+S+D | `###/##./#.#` | 3 | XIV, I, XIV, VIII, XVI, VIII, XIII |
| A3 | m, m+S+D | `###/#.#/#.#` | 2 | III, IX, XVI, IX, XV, XVI, XV |
| A4 | m+D, m+S-D | `##./##./###` | 3 | I, V, VII, XI, IX, X, VIII |
| A5 | m-S+D, m+S-D | `###/.#./###` | 3 | XIV, VII, VII, III, VII, VII, XIV |
| A6 | m+D, m+S | `.#./###/###` | 4 | V, VI, X, VI, XII, X, IV |
| A7 | m, m+S | `.##/#.#/###` | 3 | IX, II, IX, XII, XII, XV, XV |
| A8 | m-D, m+D | `##./###/.##` | 5 | XI, VI, XI, II, XI, VI, XI |

**Canonical names** (`surfaces/invariants/configurations.json`; correspondence computed by `names.py`). Seven cells: A1 = `7b`, A2 = `7d`, A3 = `7h`, A4 = `7e`, A5 = `7f`, A6 = `7c`, A7 = `7g`, A8 = `7a`. Six cells (Bremner's labels): I = `6m`, II = `6k`, III = `6p`, IV = `6a`, V = `6o`, VI = `6c`, VII = `6h`, VIII = `6g`, IX = `6n`, X = `6f`, XI = `6b`, XII = `6j`, XIII = `6d`, XIV = `6i`, XV = `6e`, XVI = `6l`. New files of this folder use the canonical names.

Exact list with the removed cells: `sixsets.txt`. **Bremner's square** (m : S : D) = (180625 : -41496 : 138600) has non-square cells m - S and m - S + D; its configuration is A1 (an image of the released pair {m+S, m+S+D} under the board symmetry (i, j) -> (-i, j)). In its own coordinates its seven six-square subconfigurations are XIII (drop m-S-D), X (m-D), XV (m), IV (m+D), VII (m+S-D), XI (m+S), VIII (m+S+D).

The covering group of X_A -> P^2 is G = (Z/2)^7 / diagonal; its characters are the even subsets T of A, with sqrt(prod_{c in T} l_c / L^{|T|}) as eigenfunction. For a subspace W of characters, Y_W is the cover of P^2 obtained by adjoining these square roots for T in W; it is the quotient of X_A by the subgroup orthogonal to W, and it depends only on W (a set of subsets of the nine cells). So all quotients of all X_A form one catalogue: the subspaces W whose support (union of members) has at most seven cells, and Y_W is a quotient of X_A iff its support lies in A. r = dim W, n = size of the support (the number of branch lines).

## 2. The catalogue (task 1)

### 2.1 Three lemmas

**Lemma 1 (local structure).** *Let p be a crossing point of the arrangement with set of lines L_p (two or three cells), W_p = {T ∩ L_p : T in W} and d = dim W_p. Over a neighbourhood of p the surface Y_W consists of 2^(r-d) copies of the normal cover of (C^2, 0) obtained by adjoining sqrt(prod_{c in T'} l_c) for T' in W_p, and that germ is:*

| d | lines | W_p | germ |
|---|---|---|---|
| 1 | any | <T0>, abs(T0) = 1 | smooth |
| 1 | any | <T0>, abs(T0) = 2 | A1 (y^2 = uv) |
| 1 | 3 | <T0>, abs(T0) = 3 | D4 (y^2 = uv(u+v)) |
| 2 | 2 | everything | smooth (x^2 = u, y^2 = v) |
| 2 | 3 | {T : abs(T ∩ U) even}, abs(U) = 1 | smooth |
| 2 | 3 | same, abs(U) = 2 | A3 |
| 2 | 3 | same, abs(U) = 3 (the even subsets) | cyclic quotient singularity 1/4(1,1), called Q4 below |
| 3 | 3 | everything | A1 (z^2 = a x^2 + b y^2) |

*Proof.* Lines not through p are units near p and have analytic square roots there, which splits the local extension into 2^(r-d) copies of the cover defined by W_p. The germs: for U = {v, w}, first x^2 = u, then z^2 = v(a x^2 + b v), a double cover branched along two smooth branches with contact of order 2, i.e. z^2 = V^2 - x^4: A3. For U = {u, v, w} the cover is the quotient of the A1 cone (the case d = 3) by the element changing the sign of all three roots; writing the cone as C^2/{±1} with x = s^2 - t^2, y = 2st, z = s^2 + t^2 this element lifts to (s, t) -> (is, it), so the germ is C^2/μ4 with μ4 acting by scalars, the cone over the rational normal quartic, resolved by one (-4)-curve. The other cases are standard. ∎ *(written proof, unrefereed; every case is also cross-checked numerically by Noether's formula below.)*

**Lemma 2 (invariants).** *All singularities of Y_W are quotient singularities, hence rational, and for the minimal resolution Ỹ: q = 0, χ(O) = Σ_{T in W} (|T|/2 - 1)(|T|/2 - 2)/2, p_g = Σ_{T in W, |T| >= 6} C(|T|/2 - 1, 2); K_Y ≡ π^*((n/2 - 3)H), and K_Ỹ^2 = 2^r (n/2 - 3)^2 - #Q4.*

*Proof.* Pardini, "Abelian covers of algebraic varieties", J. reine angew. Math. 417 (1991), Thm 2.1 and Prop. 4.1: π_* O_Y = ⊕_T L_T^{-1} with 2L_T = Σ_{c in T} l_c, so L_T = O(|T|/2); take cohomology on P^2. K_Y = π^*K_{P^2} + R with 2R = π^*(sum of the n branch lines). The discrepancy of 1/4(1,1) is -1/2 and E^2 = -4. ∎ *(written proof, unrefereed)*

**Lemma 3 (Kodaira dimension).** *n <= 5: Ỹ is rational. n = 6: Ỹ is K3 if the support is in W and there is no Q4 point, Enriques if the support is not in W and there is no Q4 point, rational if there is a Q4 point. n = 7: let P_1, ..., P_s be the triple points of type Q4 in the base. Then K_Ỹ ≡ (1/2) π'^*(H - E_1 - ... - E_s), where π' is the induced cover of the blow-up of P^2 at the P_k; hence Ỹ is of general type if s = 0, properly elliptic (the fibration is induced by the lines through P_1) if s = 1, birationally K3 (p_g = 1) or Enriques (p_g = 0) if s >= 2 and the P_k are collinear, and rational if they are not collinear.*

*Proof.* At a Q4 point the three inertia elements sum to zero, so the exceptional line E_k of the blow-up is not branched and the cover of the blow-up is smooth along the preimage of E_k, which consists of 2^(r-2) disjoint (-4)-curves; the strict transforms of the three lines are H - E_k. Hence K = π'^*(K_Bl + (1/2) Σ branch) = π'^*((n/2 - 3)H + Σ E_k - (3/2) Σ E_k). For n = 7 this is (1/2)π'^*(H - ΣE_k); for n = 6 it is -(1/2)π'^*(ΣE_k). Iitaka dimension is invariant under finite surjective pull-back, and on the blow-up κ(H - E_1) = 1, κ(H - ΣE_k) = 0 when the P_k lie on a line M (it is the strict transform of M, of negative self-intersection when s >= 2), and -∞ otherwise. With q = 0 the classification of surfaces gives the rest; the program also checks p_g <= 1 for κ = 0 and p_g = 0 for κ = -∞, as it must. For n = 6 without Q4 points K_Y ≡ 0 with canonical singularities, so Ỹ is minimal with κ = 0, q = 0. ∎ *(written proof, unrefereed)*

**Check.** For every subspace W the program computes the topological Euler number of Ỹ independently, by stratifying P^2 (open part, open line pieces, crossing points, each counted with its number of preimages) and adding, for each resolved singularity, the number of exceptional components (for Q4: the Euler difference between the (-4)-curve and the point), and asserts 12 χ(O) = K^2 + e. It holds for all 13,344 pairs (A, W) up to Stab(A) (7,727 subspaces W up to the board group; computer algebra, exact).

### 2.2 Results

`catalogue.py` enumerates, for each of the eight configurations, the 2,825 subspaces of the six-dimensional character space (before the stabiliser quotient), up to the stabiliser of A in the board group, and writes `catalogue.txt` (every type with χ, p_g, K^2 and singularities, with multiplicities) and `catalogue.json` (every class up to the board group, its non-zero members as 9-bit masks with the key `cell_bits`, and its invariants). Running time about 5 s. Summary per configuration (classes up to Stab(A); "non-minimal" marks the seven-line K3 and Enriques surfaces of Lemma 3; `summary.txt`):

| A | rational | K3 | Enriques | K3, seven lines | Enriques, seven lines | properly elliptic | general type | total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A1 | 887 | 469 | 278 | 55 | 4 | 340 | 792 | 2825 |
| A2 | 459 | 257 | 172 | 14 | 4 | 174 | 457 | 1537 |
| A3 | 416 | 242 | 194 | 8 | 1 | 103 | 513 | 1477 |
| A4 | 849 | 469 | 315 | 33 | 3 | 273 | 883 | 2825 |
| A5 | 249 | 136 | 95 | 8 | 1 | 99 | 245 | 833 |
| A6 | 490 | 257 | 142 | 26 | 3 | 197 | 422 | 1537 |
| A7 | 441 | 242 | 169 | 11 | 2 | 159 | 453 | 1477 |
| A8 | 277 | 136 | 68 | 26 | 2 | 123 | 201 | 833 |

Types that matter (all statements: computer algebra on top of Lemmas 1-3):

- **Double planes (r = 1).** y^2 = l_a l_b: quadric cone (one A1). y^2 = four lines: K^2 = 2, a (nodal) **del Pezzo surface of degree 2** — six A1 if no three of the four lines are concurrent, one D4 and three A1 otherwise (the brief's "degree 4" should read degree 2; the pencils of lines through a node give conic bundles). y^2 = six lines: K3, with an A1 for every double point and a D4 for every triple point of the six lines.
- **K3 towers (n = 6).** For each six-cell B ⊂ A the K3 quotients are exactly the Y_W with support B and B in W; the largest is the six-square surface X_B (r = 5, four A1 points over each triple point of B), the smallest the double sextic Y_B (r = 1). All of them are dominated by X_B (by maps over the plane), so they share the Picard number of X_B. With B not in W they are Enriques surfaces or, with a Q4 point, rational.
- **Seven-line K3 and Enriques surfaces (n = 7, s = 2 or 3 collinear Q4 points).** They exist for every configuration: K3 up to character rank r = 4 (X_A -> Y of degree 4), Enriques only up to r = 3 (degree at least 8). Since all seven lines branch, these quotients are not dominated by any X_B through a map over the plane. In all 201 cases (157 K3 and 18 Enriques with s = 2, 24 K3 and 2 Enriques with s = 3; classes up to Stab(A)) the line M through the Q4 points is a cell line of A, so K_Ỹ = (1/2)π'^*(M̃) is supported on the ramification curve over M, whose components are the curves to contract. For s = 2, blowing up the two points and contracting M̃ turns the base into P^1 x P^1 and the surface into a cover of P^1 x P^1 branched along two fibres of each ruling (the other lines through the two points) and two (1,1)-curves (the two remaining lines). The maximal ones are listed in `special_k3.txt`. Their obvious elliptic fibrations are again the pencils of lines through the Q4 points.
- **Properly elliptic quotients (n = 7, s = 1).** Up to r = 5: X_A is a double cover of a properly elliptic surface with χ = 4, p_g = 3, K^2 = 0 (one Q4 point; the fibration is the pencil of lines through it).
- **Campedelli quotients.** For every configuration there are three-dimensional W with χ = 1, p_g = 0, K^2 = 2 and only A1 points, one for each collinear triple in A (2 to 5 of them; 14, 8, 10, 17, 4, 7, 8, 3 classes for A1, ..., A8). These are the classical Campedelli surfaces: the seven lines get the seven distinct non-zero labels of F_2^3 (a Fano-plane labelling), with the labels of every collinear triple of A linearly independent.

**Cross-check with Auel-Singer (arXiv:2609.09351, Section 4).** Their magic quartic del Pezzo surfaces (projections of the nine-square surface to P^4, i.e. five square cells) are our quotients with r = 4, n = 5 (K^2 = 4, smooth or with 2 or 4 nodes); their magic octic K3 surfaces are our X_B (r = 5, n = 6), and their node counts (Table 2: 0, 4, 8, 12) are our 4 x (number of collinear triples in B); their magic Enriques surfaces covered by Bremner's octic K3 are among our Enriques quotients with support III. Their "discriminant double covers" (Mukai partners) are double planes over the dual net of quadrics, not quotients of X_A, and do not appear here.

**Proposition 1 (Campedelli structure).** *For every seven-cell set A there is a subgroup H ≅ (Z/2)^3 of the covering group acting freely on X_A; Z = X_A/H is a numerical Campedelli surface (p_g = 0, K^2 = 2) with k nodes, k the number of collinear triples in A, and the minimal resolution of X_A is the universal cover of the minimal resolution of Z; π_1 = (Z/2)^3.* 

*Proof.* Freeness is equivalent to: the image of every inertia group meets H trivially, i.e. the images of the seven inertia elements in G/H = F_2^3 are non-zero and distinct (lines and double points) and independent at the collinear triples (triple points); the catalogue exhibits such W for every A. Then X_A -> Z is étale, including at the nodes (8 nodes of X_A over each node of Z). X_A is a complete intersection of four quadrics in P^6 with isolated singularities, hence simply connected (Enriquez-Jarossay-Saettone-Svoray, arXiv:2310.12710, Theorem A, for irreducible complete intersections with isolated singularities), and resolving the nodes does not change π_1 (van Kampen: both π_1(X̃_A) and π_1(X_A) are the quotient of π_1 of the smooth locus by the normal closure of the images of the links S^3/{±1}, since the exceptional curves are simply connected). ∎ *(written proof, unrefereed.)* The construction is the classical one (Campedelli; see Kulikov, "Old examples and a new example of surfaces of general type with p_g = 0", Izv. Math. 68 (2004)). It changes nothing about curves (rational curves on X_A are exactly the components of preimages of rational curves on Z, and every component of the étale pull-back of a curve of geometric genus 1 on Z has genus 1, by Riemann-Hurwitz; on the resolutions this includes the rational exceptional curves above the exceptional curves downstairs), but it gives a model with p_g = 0 and K^2 = 2, which is the natural object for the explicit symmetric-differential methods of Bruin-Thomas-Várilly-Alvarado.

## 3. Special structure: Kummer surfaces (task 2)

### 3.1 Six grid points on a conic: the hexagon (configuration III)

**Proposition 2.** *Exactly two six-subsets of the nine dual grid points lie on a smooth conic: the complements of the two central lines i = j and i = -j, one board orbit, Bremner's configuration III (the two outer columns, or rows, of the board). For B = complement of i = -j the conic is i^2 - ij + j^2 = w^2 and the six lines are tangent to the conic 4(S^2 + SD + D^2) = 3m^2; for the other one, 4(S^2 - SD + D^2) = 3m^2. These are Carlson's two conics, and the two conics tangent to six cell lines of the owner's earlier squares attack (`prior/squares/REPORT.md`, item A4).* (`sixsets.py`: exhaustive rank test of the 6 x 6 conic matrices; the conic equations are the dual conics; computer algebra, exact.)

All other six-sets on a conic lie on a pair of lines (two parallel grid lines: configurations II and XIII, Section 3.2).

**Proposition 3 (Kummer structure of III).** *(a) The double sextic Y_III : y^2 = prod_{c in III} l_c is birational to the Kummer surface Km(J(C)), where C : y^2 = f(x) and the roots of f are the parameters of the six points of tangency on the conic. (b) The conic has a projective automorphism of order 6 defined over Q permuting the six points cyclically (on the dual side the linear map (i, j) -> (i - j, i) preserves i^2 - ij + j^2 and permutes the six grid points of B cyclically; it is not a symmetry of the whole arrangement), so over the algebraic closure C ≅ {y^2 = x^6 - 1}, and J(C) is isogenous to E_0 x E_0 with E_0 : y^2 = x^3 + 1 (j = 0, CM by Z[ω]) through the bielliptic quotients x -> x^2 and x -> x^-2; hence ρ = 20. (c) The six-square surface X_III is birational to Km(J(C)) as well, and the quotient map X_III -> Y_III is induced by multiplication by 2 on J(C). (d) The preimage of the conic in Y_III splits into two smooth rational curves.*

*Proof.* (a) is classical: a double plane branched along six tangents of a conic is the projection of the Kummer quartic from a node (Hudson, Kummer's quartic surface; Birkenhake-Lange, Complex Abelian Varieties, Ch. 10). (b) An automorphism of P^1 of order 6 with an orbit of size 6 is x -> ζ_6 x in a suitable coordinate over the algebraic closure, so the six points are the roots of x^6 = const. (c) Pull the plane back to J = J(C) through the Kummer map. The line of a tangent l_k is the projection of a trope through the node, so l_k/l_k' has divisor 2(Θ_k - Θ_k') with Θ_k = Θ + (w_k - w_0); the class of Θ_k - Θ_k' is the non-zero 2-torsion point w_k - w_k', and these generate J[2]. Adjoining all sqrt(l_k/l_k') to k(J) therefore gives the étale cover of J with group Pic^0(J)[2], which is [2] : J -> J. The function field of X_III is generated over k(Y_III) = k(J)^{±1} by the same square roots; it is the fixed field of an element x -> -x + τ (τ 2-torsion) of the group {x -> ±x + τ} of k(J)/k(Y_III) via [2], because it cannot contain k(J) (a K3 surface does not dominate an abelian surface). Translating by a half of τ identifies it with k(Km J). (d) Every l_k has even contact with the conic. ∎ *(written proof, unrefereed; ρ(X_III) = 20 agrees with Bremner, Acta Arith. 99 (2001), Section 3, and Auel-Singer, Table 2.)*

**Consequences for seven squares.** A3 and A5 are the configurations containing III (A3 = III plus a corner on its excluded central line, A5 = III plus the centre). The seventh line meets the conic transversally in two points, so by Lemma 6 below (b = 2) **the preimage of Carlson's conic in X_A3 and X_A5 consists of rational curves**; in X_8 for the two eight-cell sets containing III it consists of genus-1 curves (b = 4), and in X_9 of genus-5 curves (b = 6, s = 3), in agreement with Carlson. These curves carry no rational board with seven non-zero squares: on the conic 3(m^2 - a^2) is a square for each of the three opposite offsets a of the hexagon, so each opposite pair inside III contains a non-square unless an entry vanishes (the observer's argument; identities checked in `curve_checks.py`, which also recomputes the values b = 2, 4, 6 for seven, eight and nine cells). Over Q(√3) they carry Bremner's eight-square family: his example (2) in Bremner II, with centre 532, has S = 176√3, D = 130√3 and lies exactly on Carlson's conic (`curve_checks.py`, item 4); its eight-cell set is III plus the two outer cells of the middle row, where b = 4 (genus 1).

### 3.2 Two parallel progressions (configurations II and XIII): Km(E x E)

Credit: rows and columns of a board as three-term progressions giving points of y^2 = x^3 - x over Q(sqrt(d)), and the single-axis and two-axis surfaces built from them, are from the owner's earlier squares attack (paused, Dec 2026, previously unpublished): `prior/squares/REPORT.md`, items B3-B5. Proposition 4 is the two-row case of that picture, made into a birational model of the six-square surface.

**Proposition 4.** *Let B consist of two parallel full progressions with common difference d (a linear form; for XIII the rows i = 0, 1 or i = -1, 0 with d = D, for II the columns j = ±1 with d = S), and let X, X' be the middles of the two progressions divided by d. Put E : y^2 = x^3 - x and, for e in {0, 1, -1}, h_e(Q) = (x(Q)^2 - 2e x(Q) + 1 - 2e^2)/(2y(Q)), so that x(2Q) - e = h_e(Q)^2. Then over the algebraic closure*
    Φ : E x E -> X_B,  (Q, Q') -> (cells) = (h_e(Q), h_e(Q'))_{e}  over (X, X') = (x(2Q), x(2Q')),
*is a rational map of degree 2 identifying X_B birationally with Km(E x E) = (E x E)/⟨(-1, -1)⟩. Over Q, a rational point of X_B with d ≠ 0 is a pair of points of 2E_d(Q), E_d : y^2 = x^3 - d^2 x, with x-coordinates the two middles.*

*Proof.* The cells are d(X + j), j = -1, 0, 1, and d(X' + j). Over k(X) the three square roots of X - e generate the function field of E (degree 8 = deg x∘[2]), with Galois group {±1} x E[2] acting on (h_e) by the eight sign vectors; -1 acts by (-1, -1, -1). Points of X_B over (X, X') are the 32 sign classes of (h_e(Q), h_e(Q')) modulo a global sign, and the stabiliser of a sign class in the group of order 64 is {(1,1), (-1,-1)}. ∎ *(written proof, unrefereed.)*

Half of the seven-square configurations are double covers of Km(E x E): **A1 (Bremner's), A2, A7, A8**. In the coordinates of Proposition 4 the seventh cell is, up to the factor d,

| configuration | B | seventh cell |
|---|---|---|
| A1 (Bremner) | rows i = 0, 1 (X = middle of row 0, X' = of row 1); seventh m - S - D | F_a = 2X - X' - 1 |
| A2 | rows i = 0, -1 (X = middle of row 0, the centre m/D; X' = middle of row -1); seventh m + S | F_b = 2X - X' |
| A7 | columns j = ±1; seventh m - S | F_c = (X + X')/2 - 1 |
| A8 | columns j = ±1; seventh m | F_d = (X + X')/2 |

**Rational curves of X_B.** Every elliptic subgroup of E x E is Z_0 = {(φ_0 s, φ_1 s)} with (φ_0 : φ_1) in P^1(Q(i)); every symmetric translate of it maps to a rational curve on Km(E x E) = X_B, whose plane image is (X, X') = (x(2φ_0 s), x(2φ_1 s)). The curves (X, X') = (μ_T0 x(2φ_0 s), μ_T1 x(2φ_1 s)), with μ_T the Möbius action of T in E[2], are the plane images of the translates Z_0 + t with 2t = (T0, T1); on X_B they are rational when the translate is symmetric and of genus 1 otherwise (the census in Section 4.1 computes b_B for each). All of them factor through w = x(2s), which is a birational parameter of the plane image in every case of the census.

## 4. The pull-back test (task 4)

**Lemma 6 (pull-back test).** *Let Γ ⊂ P^2 be an irreducible curve not contained in the arrangement, ν : Γ̂ -> P^2 its normalisation, g = g(Γ̂). For P in Γ̂ let v_P in F_2^A be the vector of orders ord_P(l_c ∘ ν) mod 2 (in a local trivialisation; another trivialisation adds a constant vector), and let b_A(Γ) be the number of P at which v_P is not constant. Every irreducible component D of the preimage of Γ in X_A has normalisation D̂ -> Γ̂ Galois with group (Z/2)^s, branched exactly at those b points with index 2, and 2g(D̂) - 2 = 2^s (2g - 2) + 2^(s-1) b. Hence g(D̂) = 0 iff g = 0 and b in {0, 2, 3}, and g(D̂) = 1 iff (g = 0 and b = 4) or (g = 1 and b = 0); b = 1 never occurs.*

*Proof.* The function field of D is the Kummer extension of k(Γ̂) generated by the square roots of l_c/l_c0 ∘ ν (c in A); its group is (Z/2)^s, and P ramifies (tamely, index 2) iff some l_c/l_c0 has odd order at P, i.e. iff v_P is not constant. Riemann-Hurwitz; inertia elements of the b points sum to zero, which excludes b = 1 and forces s = 1 for b = 2, s = 2 for b = 3. ∎ *(written proof, unrefereed.)*

The test does not depend on the quotient used to find Γ: quotients only produce candidates Γ with small b_B for subsets B, and the seventh line then has to have even contact with Γ at all but at most four points. Applied to a fibre of an elliptic fibration of X_B through a triple point (a line), b_A = 5 generically (genus 5 on X_A), and b_A = 4 exactly for the lines through a second crossing point: these are lines, left to the low-degree census.

### 4.1 The Kummer family on Km(E x E)

`kummer_gauss.sage` computes b_B and b_A for every curve of Section 3.2 with N(φ_0) + N(φ_1) <= NMAX and all 16 two-torsion twists, for the four configurations A1 = `7b`, A2 = `7d`, A7 = `7g`, A8 = `7a`, with the actual seventh-cell factors of Proposition 4. Every curve is parametrised by w = x(2s); the script checks that w -> (X, X') is birational onto the plane image (it is in every case) and counts, exactly, the points of P^1_w over the algebraic closure where some ratio cell/cell has odd order (degree of the lcm of the odd parts of the square-free decompositions over Q(i), plus the point at infinity): this is b of Lemma 6 on the normalisation. Every curve also gets a degeneracy test (a repeated or zero entry identically along the curve). `census_hits.sage` gives the implicit equation of each hit (resultant factor vanishing identically on the parametrisation), its field of definition and, for curves over Q, the exact square-class test on the birational parameter.

**What changed (referee, `reviews/quotients/REPORT.md`, defect 1).** The first version of this section counted odd places on u = x(s), a degree-4 cover of the normalisation; there the points over w = 0, 1, -1 have even ramification and lose their parity, so the old counts were not those of Lemma 6 and the old completeness statement was not justified. The hits found then remain hits (a genus <= 1 cover maps onto the relevant component), and the corrected census finds no new plane curve: the same nine plane images and the same obstructions. The branch number changes from 0 to 3 for the A2 quartic and for the A2 line, and the histogram below replaces the old one.

**Results (computer algebra, exact), restricted to N(φ_0) + N(φ_1) <= 10.** 92 elliptic subgroups, all 16 twists, four seventh-cell types; outputs `kummer_gauss_N10.out`, `kummer_hits_N10.out` (93 s CPU). Histogram of b_A on the normalisation:

| b_A | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `7b` (a) | 8 | 32 | 48 | 40 | 128 | 128 | 192 | 128 | 256 | 224 | 192 | 96 |
| `7d` (b) | 24 | 8 | 32 | 80 | 152 | 24 | 128 | 256 | 288 | 96 | 192 | 192 |
| `7g` (c) | 8 | 16 | 32 | 72 | 128 | 64 | 160 | 224 | 256 | 128 | 224 | 160 |
| `7a` (d) | 8 | 8 | 64 | 136 | 64 | 128 | 96 | 352 | 128 | 320 | — | 160 |

The 112 curves with b_A <= 4 consist of 40 degenerate ones (an entry identically repeated or zero, e.g. X = X') and 72 non-degenerate ones, which have only nine distinct plane images (X, X' as in Proposition 4):

| plane curve (affine X, X') | configuration | b_A | field | obstruction to a rational board (`census_hits.sage`, `hits_obstruction.py`) |
|---|---|---|---|---|
| X + X' = 0 (line) | `7b`, `7d` | 4 (`7b`), 3 (`7d`) | Q | (X - 1)(X' + 1) = -square |
| X X' = 1 (conic) | `7g` | 4 | Q | X · seventh = 2 · square |
| X X' = -1 (conic) | `7a` | 4 | Q | X X' = -square |
| X X' - X + X' + 1 = 0 (conic) | `7b` | 4 | Q | (X + 1)(X' - 1) = -2 · square |
| 2X X' + i(X'^2 - 1) = 0 and its conjugate (two conics) | `7b` | 4 | Q(i) only | — (finitely many rational points) |
| X^4 + 4X^3 X' + 2X^2 - 4X X' + 1 = 0, i.e. X' = -R_2(X) (quartic Γ_A2) | `7d` | 3 | Q | (X' - 1) · seventh = -square |
| X (X'^2 + 1)^2 = 4X'(X'^2 - 1) (quintic) | `7d` | 4 | Q | (X - 1)(X + 1) = -square |

The obstruction test is exact: on a birational parametrisation over Q it finds an even product of cells that is a non-square constant times a square in Q(t), which is impossible at a rational point with all seven cells equal to a common factor times squares. So **in the range N(φ_0) + N(φ_1) <= 10 the Kummer family on Km(E x E) yields no seven-square board over Q**; over Q(i) it yields Theorem 7. The extensions to N <= 14 (all twists) and N <= 18 (untwisted) are reported in `PART2.md`, section 2. The lines and conics belong to the low-degree census; the quartic and the quintic are new. Nothing is claimed beyond the tested norms: the growth of b_A with the norm is only observed.

**Theorem 7 (a rational curve on X_A2).** *Let R_2(x) = (x^2+1)^2/(4x(x^2-1)) (so x(2P) = R_2(x(P)) on E). On the plane quartic*
    Γ_A2 : D^4 + 4D^2 S m - 2D^2 m^2 - 4S m^3 + 5m^4 = 0,
*parametrised by m = X, S = X - X', D = 1 with X = R_2(u), X' = -R_2(X), the seven cells of A2 (all but m+S-D, m+S+D) satisfy*
    κ·(m + jD) = (u^2 + 2ju + 1 - 2j^2)^2 (j = -1, 0, 1),   κ·(m + S) = square,   κ·(m - S + jD) = -(square),   κ = 4u(u^2 - 1),
*with explicit squares in Q(u) (`curve_A2.py`): each product κ·cell is a signed square, so each cell is ±1/κ times a square; the nine entries are pairwise distinct and non-zero as functions of u. Hence the preimage of Γ_A2 in X_A2 consists of rational curves defined over Q(i), with b_A2 = 3 on the normalisation P^1_X of Γ_A2. They carry no rational point with seven non-zero rational squares: the cells m - S + jD are -1/κ times squares and m + jD are 1/κ times squares, so -1 would be a square.* *(computer algebra, exact; independently confirmed in `reviews/quotients/REPORT.md`, which finds 16 rational components over Q(i); the identity behind it is x(2P) + 2x(P) = λ(P)^2, λ the tangent slope, together with x(iP) = -x(P).)*

Example (u = 2, after clearing denominators and removing the common square factor 70^2; magic sum 367500): 1299^2, -1249^2, 490^2 / -1151^2, 350^2, 1569801 / 70^2, 1805001, -1201^2: seven distinct Gaussian squares in the A2 pattern. Literature searched (local copies: Bremner I and II, Auel-Singer §§1, 3.2, 4, Carlson, the MagicNumbers archive, grep for Q(i) and Gaussian constructions): the known families over Q(i)-extensions (Bremner I's nine-square family over Q(i, sqrt(q^3 - q)), Auel-Singer Props. 3.3-3.4 and their biquadratic families) all have centre 0, which our curve does not; we found no non-degenerate rational curve on a seven-square surface beyond lines and conics in these sources. It does not help over Q, but it shows that the classification of rational curves on X_A must allow curves of plane degree 4 defined over Q(i) (its lift).

## 5. Fibrations (task 3)

Genus-one fibrations of the K3 quotients, all as statements about the plane (Lemma 6 with B in place of A; computer algebra where marked):

- **X_B, lines through a triple point Q of B.** On a line through Q the cover is branched at Q and at the three other lines (b_B = 4); the fibre components have genus 1 and the Stein factorisation is the (Z/2)^2-cover C of the pencil branched at the three lines through Q, a rational curve. Through a double point of B the fibres have genus 5. These are the only genus-1 pencils of lines on X_B.
- **Y_B (double sextic), lines through any crossing point of B**, and **pencils of conics through four crossing points of B in general position**: on the general member the double cover is branched at exactly four points (base points on three lines count, base points on two do not, and 12 - Σ(lines through base points) simple intersections remain), so every such pencil is a genus-1 fibration of Y_B. For lines through a triple point the Weierstrass model is W^2 = κ(t) Π_{c}(z - e_c(t)) with κ the product of the three forms through Q (cubic in t) and the e_c linear: full 2-torsion; additive fibres (I0*, or I2* when that line also passes through a crossing of two of the other three lines) at the three lines through Q, I0* at a line through a second triple point, I2 at the lines through Q and a crossing of two of the other lines (`bremner_fibres.sage` prints the configurations).
- **Km(E x E) (II, XIII)**: one genus-1 fibration for every elliptic subgroup Z_0 = {(φ_0 s, φ_1 s)}, with fibres the images of the translates of Z_0 and Mordell-Weil group containing the images of the complementary subgroups. The two line pencils through the triple points of the two progressions are Z_0 = E x 0 and 0 x E: four I0* fibres (at the 2-torsion translates), geometric Mordell-Weil group Hom(E, E) ⊕ (Z/2)^2 ≅ Z[i] ⊕ (Z/2)^2 (rank 2 = 20 - 2 - 16), sections the graphs s -> (s, φ(s) + T); over Q only φ in Z.
- **Km(J(C)) (III)**: likewise one genus-1 fibration per elliptic subgroup of J(C) ~ E_0 x E_0 (not made explicit here).

**What the fibrations give for seven squares.** On a fibre of any of these pencils, the seventh line is a further branch locus. For line and conic pencils the members with b_A <= 4 are lines through a second crossing point or conics with extra contact: low-degree curves, left to the census track. Curves of higher degree arise as **sections** and multisections. On Km(E x E) the sections of the two line fibrations are the curves of Section 3.2 with φ_0 or φ_1 a unit, which `kummer_gauss.sage` tests together with all other elliptic subgroups; the non-degenerate ones with b_A <= 4 are the lines and conics of the table in Section 4.1 and Γ_A2 (Theorem 7, a section: (φ_0, φ_1) = (1, 2i)); the quintic of that table, (φ_0, φ_1) = (2, i), is a multisection of both.

**Pencils through the triple points of Bremner's configuration** (`bremner_fibres.sage`, output `bremner_fibres.out`; Kodaira types from the valuations of c4, c6, Δ of the Weierstrass model W^2 = κ(t) Π(z - e_c(t)); Euler number 24 in all 16 cases; ρ from Auel-Singer, confirmed in `reviews/picard-k3/REPORT.md`; on X_B the fibration is the base change to the conic C, ramified over the three lines through Q, where I_n* becomes I_2n and I_n becomes I_2n):

| triple point Q (lines) | B (label, ρ) | singular fibres of Y_B | MW rank of Y_B pencil | MW rank on X_B |
|---|---|---|---:|---:|
| (0:1:0) (m-D, m, m+D) | XIII, 20 | 4 I0* | 2 | 2 |
| | VII, 19 | 2 I0*, 2 I2, I2* | 1 | 3 |
| | XI, 19 | I0*, I2, 2 I2* | 0 | 1 |
| | VIII, 18 | 2 I0*, 2 I2, I2* | 0 | 2 |
| (1:-1:0) (m+S-D, m+S, m+S+D) | XIII, 20 | 4 I0* | 2 | 2 |
| | X, 19 | 2 I0*, 2 I2, I2* | 1 | 3 |
| | XV, 18 | 2 I0*, 2 I2, I2* | 0 | 2 |
| | IV, 20 | I0*, I2, 2 I2* | 1 | 2 |
| (1:0:1) (m-S-D, m-D, m+S-D) | XV, 18 | 2 I0*, 2 I2, I2* | 0 | 2 |
| | IV, 20 | I0*, I2, 2 I2* | 1 | 2 |
| | XI, 19 | I0*, I2, 2 I2* | 0 | 1 |
| | VIII, 18 | 2 I0*, 2 I2, I2* | 0 | 2 |
| (0:1:-1) (m-S-D, m, m+S+D) | X, 19 | 2 I0*, 2 I2, I2* | 1 | 3 |
| | IV, 20 | I0*, I2, 2 I2* | 1 | 2 |
| | VII, 19 | 2 I0*, 2 I2, I2* | 1 | 3 |
| | XI, 19 | I0*, I2, 2 I2* | 0 | 1 |

(geometric Mordell-Weil ranks by Shioda-Tate: computer algebra on top of the cited Picard numbers.) The torsion sections include the ones given by the other three lines of B. The positive ranks on X_B show that non-torsion sections exist on every one of these fibrations; whether they are all of the "linear type" exhausted by the MagicNumbers project was not checked, and generators over Q(t) were not computed (Next, item 2).

## 6. Bremner's square on the quotients

Bremner's point P_Br = (180625 : -41496 : 138600), configuration A1 in its own coordinates (non-squares m - S and m - S + D). Its rows i = 0 (205^2, 425^2, 565^2) and i = 1 (23^2, 373^2, 527^2) are two progressions with common difference D = 138600 = 154·30^2, so P_Br lies on the six-square surface X_XIII (B = A_Br minus m - S - D) and, by Proposition 4, corresponds to a pair of points of E_D : y^2 = x^3 - D^2 x with x-coordinates of their doubles m and m + S.

**Proposition 8 (computer algebra, PARI `ellrank`, `ellsaturation`, `ellisdivisible`, exact up to the regulator computation; rank, basis and the 16 infinite-order statements confirmed independently with PARI and eclib in `reviews/quotients/REPORT.md`).** *E_D(Q) has rank 2 and torsion (Z/2)^2, with generators G1 = (-88200, 31752000), G2 = (315000, 158760000) (saturated at all primes up to 100). The halves of the two progression points are Q0 = -G1 and Q1 ≡ -G2 modulo torsion; in particular Q0, Q1 are independent and generate E_D(Q) modulo torsion.* (Script `bremner_kummer.gp`.) The seventh condition reads 2x(2Q0) - x(2Q1) - D = 289^2.

Consequences, all within the Kummer model of X_XIII (written arguments on top of Proposition 8):
- P_Br lies on **no rational curve of X_XIII coming from an elliptic subgroup** and defined over Q: such a curve would force n_1 Q0 = n_0 Q1 + torsion. Over the algebraic closure the same holds, because φ(Q0) for φ in Z[i] \ Z is not rational unless Q0 is torsion.
- On the two line fibrations of X_XIII (lines through the triple points of rows 0 and 1) P_Br lies on the fibres {Q0} x E and E x {Q1}, each a twist of E with Mordell-Weil rank 2 over Q, and **is not on any section** (sections are graphs of s -> φ(s) + T). This is the fibration on which the known point is not explained by a section; every rational point of these fibres is a six-square board (the classical families), and the seventh condition cuts the fibre in a genus-5 curve (b = 8 on the fibre, Lemma 6).
- P_Br lies on the genus-1 fibre (Q0, Q1) + Z_0 of the fibration attached to every elliptic subgroup Z_0 defined over Q; each such fibre is a twist of E with rank 2.

- **The other six K3 surfaces.** For each of the 16 pencils of the table in Section 5, the fibre through P_Br is the genus-1 curve {a_c + b_c s = square} on the line P_Br + sQ, with Jacobian E: Y^2 = Π(a_c + b_c s) and Bremner's point mapping to R = (0, Π sqrt(a_c)). In all 16 cases R has infinite order; the fibre has rank 2 (12 cases) or 3 (VII and X through (0:1:-1), VII through (0:1:0), IV through (1:0:1)), torsion of order 4 or 8 (PARI `ellrank` with matching bounds; `bremner_fibres.out`). On the double sextic Y_B the pencil's sections specialise to points of this fibre; **where the geometric Mordell-Weil rank of the Y_B pencil is 0 (7 of the 16 cases: XI and VIII through (0:1:0), XV through (1:-1:0), XV, XI, VIII through (1:0:1), XI through (0:1:-1)) Bremner's point lies on no section of that pencil** (status: computer algebra on top of the geometric Picard numbers of Auel-Singer, Table 2, which enter through Shioda-Tate and are confirmed in this repository, `surfaces/picard/REPORT.md`, refereed in `reviews/picard-k3/REPORT.md`; otherwise computer algebra plus the fact that specialisation to a smooth fibre is a homomorphism, so torsion sections specialise to torsion points; "infinite order" refers to the displayed point on the double-sextic fibre with its branch point at the pencil centre as origin, as the referee notes). On X_B itself the ranks are 1 to 3 and the question is open. These fibres are the lines through Bremner's point and a triple point; their genus-1 six-square families and the genus-5 seven-square condition on them are known from the owner's earlier squares attack (paused, Dec 2026, previously unpublished): `prior/squares/REPORT.md`, items A2 (every line through Bremner's point keeping seven squares has genus >= 5) and A3 (the 14 genus-one six-square recipes on that pencil); we recomputed only as far as stated here.

## 7. Obstructions (task 5)

**Proposition 9.** *The minimal resolution X̃_A has q = 0 and is simply connected. Hence it admits no surjective morphism onto a curve of positive genus, and no fibration over P^1 whose multiple fibres (classical multiplicities: the gcd of the multiplicities of the components of a fibre) give a base orbifold with non-trivial orbifold fundamental group; in particular no fibration onto a hyperbolic or Euclidean orbifold curve. X̃_A admits no genus-1 fibration (it is of general type).* *(written proof, independently refereed (`reviews/quotients/REPORT.md`): q = 0 by Lemma 2; π_1 as in Proposition 1; a fibration with classical multiplicities m_i induces a surjection of π_1 onto the orbifold fundamental group of the base, and hyperbolic and Euclidean orbifold curves have non-trivial orbifold fundamental group by uniformisation.)*

So there is no Campana-type or Albanese-type restriction on curves of genus <= 1 coming from X_A itself; restrictions have to come from the quotients. What the catalogue gives:
- every curve of genus <= 1 on X_A maps to a curve of genus <= 1 or to a point on each of the seven K3 surfaces X_B (B ⊂ A) and on the seven-line K3 and Enriques quotients (to a point only for exceptional curves of a resolution that are contracted in the target model);
- the general-type quotients do not satisfy c1^2 > c2 (the largest ratio K^2/χ is 2), so Bogomolov's theorem does not apply to any of them;
- the Campedelli quotient Z (Proposition 1) reduces the classification on X_A to the classification on a surface with p_g = 0, K^2 = 2, c_2 = 10 and 2 to 5 nodes: an equivalent problem, not a restriction. It is the smallest model on which symmetric-differential methods (Bruin-Thomas-Várilly-Alvarado) could be tried; the node count is far below their threshold for complete intersections, so their counting argument does not apply directly (as the literature track noted for X_A).

Dead end, recorded: "fibrations of X_A over curves of genus >= 2" do not exist (q = 0); next to try: symmetric differentials on the Campedelli quotient with its nodes as an orbifold, and the Lemma 6 test along the Mordell-Weil lattices of the K3 quotients.

## 8. Statements for Lean

Finite or elementary, ready to formalise:
1. The dual-grid incidences: exactly 8 collinear triples and 12 non-collinear pairs not in a triple (`arrangement.py`).
2. The eight seven-cell configurations up to the board group, with their stabiliser orders 1, 2, 2, 1, 4, 2, 2, 4 and the number of collinear triples they contain, 4, 3, 2, 3, 3, 4, 3, 5; Bremner's configuration is A1.
3. Exactly two six-sets of the dual grid lie on a smooth conic (the hexagons), and they form one board orbit (rank of 6 x 6 integer matrices).
4. For every seven-cell set A there is a Fano labelling of A by F_2^3 \ {0} with the labels of each collinear triple of A independent (Proposition 1; a finite search).
5. The identities of `curve_checks.py`: the duplication formula x(2Q) - e = h_e(Q)^2 on y^2 = x^3 - x, and the three opposite-pair identities on Carlson's conic.
6. Theorem 7 as polynomial identities: with X = R_2(u), X' = -R_2(X), κ = 4u(u^2 - 1), the seven products κ·cell are ± squares of the explicit rational functions printed by `curve_A2.py`; and the example board at u = 2 (eight line sums 367500, entries as listed).
7. The local-type table of Lemma 1 can be stated as a function on subspaces of F_2^3 and the catalogue counts (2,825 subspaces per configuration, the per-kind totals of Section 2.2) checked by `decide`; this is heavier but finite.

## 9. Next

Ordered by expected value:
1. **The hexagon family (A3, A5) made explicit**: elliptic subgroups of J(C) ~ E_0 x E_0 through the bielliptic structure of y^2 = x^6 - 1, plane images via the Sym^2 description of the plane (a point is a pair of tangents to Carlson's conic, a line is an involution of the conic), and the Lemma 6 test as in `kummer_gauss.sage`. Theorem 7 suggests looking for addition-law identities: on Km(E x E) the only hit came from x(2P) + 2x(P) = λ^2; on E_0 the analogous identities involve the order-3 automorphism.
2. **Mordell-Weil lattices of the line and conic pencils of the double sextics Y_B** for all seven B ⊂ A_Br: generators over Q(t) (geometric ranks from Section 5), then the Lemma 6 test on sections of small height. Expected: b grows linearly with height except for identities of the Theorem 7 kind.
3. **Genus-1 curves on Km(E x E) through the seventh line**: special translates Z_0 + t on which the seventh-cell function has only double zeros; finitely many per Z_0, computable by resultants.
4. **Seven-line K3 quotients** (Section 2.2): their elliptic fibrations come from the two Q4 points; their Mordell-Weil sections are new candidate curves involving all seven lines.
5. Cross-check Γ_A2 against the low-degree census (it is a plane quartic) and against Auel-Singer's divisors on the nine-square surface.

## 10. Reproduction

All scripts are in this folder; Python scripts use the repository's `.venv` (sympy, python-flint), Sage scripts SageMath 10.10, gp scripts PARI/GP 2.19.

| Command | Output | Time |
|---|---|---|
| `python arrangement.py` | crossing points, orbit counts 16, 8, 3, 1 | < 1 s |
| `python catalogue.py` | `catalogue.txt`, `catalogue.json` (with Noether check) | 5 s |
| `python summary.py` | `summary.txt` | 5 s |
| `python special_k3.py` | `special_k3.txt` | 5 s |
| `python sixsets.py` | `sixsets.txt` | < 1 s |
| `python curve_checks.py` | identity checks, b-values of Carlson's conic | 5 s |
| `python curve_A2.py` | Theorem 7 | 30 s |
| `sage kummer_gauss.sage NMAX [all\|none]` | Section 4.1, `kummer_gauss_N10.out` for `10 all` | NMAX = 10, all twists: 93 s CPU |
| `gp -q bremner_kummer.gp` | Proposition 8 | 5 s |
| `sage bremner_fibres.sage` | Sections 5 and 6, `bremner_fibres.out` | 1 min |
| `sage census_hits.sage kummer_gauss_N10.out` | plane equations, fields and obstructions of the hits, `kummer_hits_N10.out` | 1 min |
| `python hits_obstruction.py` | obstruction table of Section 4.1, `hits_obstruction.out` | 5 s |
