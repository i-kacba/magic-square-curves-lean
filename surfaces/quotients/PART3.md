# Seven-square quotients, part 3: Mordell-Weil groups, the known board, higher bidegrees, other configurations

Continuation of `REPORT.md` and `PART2.md` (same folder). Configuration names are the canonical ones (`names.txt`). Status labels: *written proof* (unrefereed unless stated), *computer algebra* (exact), *numerics*, *conditional*.

## 0. Outcome

1. **Mordell-Weil groups of the five fibrations of `7b` (Theorem 17, refereed).** For each of the five degree-four seven-line K3 quotients Y of `7b` and the Jacobian E of its elliptic fibration φ_u (the pencil of lines through the first Q4 crossing; base the conic w^2 = -u):
   - E(Q(w)) = Z·R_D ⊕ (Z/2)^2, where R_D is the point from the degenerate line D = 0 (a section of the genus-one model D itself in cases 1, 2, 3, 5; in case 4 D has no real section). The rank over Q is exactly 1 in every case; case 1 was settled by the PART2 referee.
   - The geometric ranks are 1, 2, 1, 2, 2, from the refereed Picard numbers.
   - In cases 2, 4, 5 the second generator H is defined over Q(√-2), Q(i), Q(√-2) respectively. It spans the anti-invariant part, so E(Q̄(w)) ⊗ Q = Q·R_D ⊕ Q·H.
2. **Bremner's point lies on no section of any of the five fibrations, over any number field (Corollary 18, refereed).** The Q-rank is 1, Bremner's point is independent of R_D on its fibre (exact certificates), and the Galois trace of a section through a rational point is a Q(w)-section through a multiple of that point. This extends the referee's case-1 result (sections over Q) to all five fibrations and to every field of definition.
3. **Lift tests on sections.** In cases 1, 2, 3, 5 the sections of the genus-one model over Q are the odd multiples of R_D; in case 4 the rows concern image curves on the cubic model. For 1, 3, 5, 7 times R_D the branch numbers are 2, 6, 14, 26 (cases 1, 3, 4) and 2, 10, 26, 50 (cases 2, 5); b = 2 is the degenerate line D = 0. The tested sections (2j+1)R_D + 2kH over Q(√d) have b >= 6. **No non-degenerate section tested lifts to genus <= 1** (checked for the listed multiples only).
4. **Bisections through the known board.** These are quadratic twists E^δ with δ a product of at most two bad-fibre factors, split at Bremner's fibre; there are 94 twists over the five cases:
   - 85 have rank 0 over Q(w), by Gusić-Tadić injectivity and PARI.
   - Exactly two have rank 1: cases 2 and 5, in both cases δ is the class of the branch function g1. Bremner's point is not in the span (exact certificate), and the genus-one-model bisections over these conics lift with b >= 16.
   - 7 are undetermined (rank <= 1, no point found).
5. **Bidegrees (2,1) and (1,2)** in the conic-parametrised normal form of `7b`, coefficients in [-7, 7]: 11,081,920 curves, none with b <= 4. Bidegree (2,2) was not run.
6. **All eight configurations (Proposition 19).** There are 19 degree-four seven-line K3 quotients up to symmetry: `7a` 3, `7b` 5, `7c` 3, `7d` 2, `7e` 3, `7f` 1, `7g` 1, `7h` 1. Each has an explicit normal form with six square conditions in (P, Q) and a Picard number from the refereed table. X_A -> Y ramifies only over the Q4 crossings in all 19. The hexagon identities for `7h`, `7f` were not done (section 6).
7. **PART2 corrections.** The referee's six corrections are applied to `PART2.md`, plus one erratum found here: `7b` has 30 classes of degree-8 seven-line K3 quotients, not 8, because the old output file was truncated (section 5).
8. **No candidate board.** Nothing was written to the private candidate file.

## 1. Mordell-Weil groups of the five fibrations (task 1)

### 1.1 Model

`sevenline_mw.sage CASE` builds the model of `PART2.md` §3.2 in Bremner's coordinates:
- l1(u) = a1 + u a2 is the pencil at P1 and l2(v) = b1 + v b2 the pencil at P2;
- u = -w^2 and v = -T with T = q^2 (κ_a = κ_b = -1 in all five cases);
- the fibre over w is D_w: r^2 = A1 T + B1, s^2 = A2 T + B2;
- the Jacobian is E: y^2 = x(x + B1 A2)(x + A1 B2), with x = A1 A2 T.

Theorem 17 is a statement about the Jacobian (cubic) model E. Here R_D is the point of E coming from the degenerate line D = 0. If D has a section over L(w), the sections of D map onto a coset of 2E(L(w)) (`reviews/quotients-part2` §3, valid over any L). Away from the 2-torsion, a point R of E is the image of a section of D iff x, x + B1A2, x + A1B2 have the square classes of A1A2, A2, A1. In cases 1, 2, 3, 5 these conditions hold at T_D = 1, so the sections of D over Q map onto the odd multiples of R_D. **In case 4 they fail:** the smooth fibre over w = 1/2 has no real point, so D has no real section, and R_D is only a point of the Jacobian (`reviews/quotients-part3` §1; there is a section over Q(i), R_D + H + (-V, 0)).

A section R of D (or, in case 4, the image curve q^2 = T(R) on the cubic model) lifts to X_7b with branch number b = #(odd points of g1 on the base) + #(odd points of g2(T(R)) off them), counted over the algebraic closure (Lemma 6). Here g1 = l_M/l_a1 and g2 = l_M/l_b1 (`PART2.md`, Proposition 11).

### 1.2 Theorem 17

**Theorem 17 (Mordell-Weil groups).** *For the five degree-four seven-line K3 quotients of `7b` (cases 1-5 of `PART2.md` §3.2) and their fibrations φ_u:*

| case | M | ρ(Y) | geometric rank | E(Q(w)) | injective specialisation w1, PARI rank bounds | second generator H | field of H |
|---|---|---:|---:|---|---|---|---|
| 1 | m+S-D | 19 (`6h`) | 1 | Z R_D ⊕ (Z/2)^2 | -10/3: 1..1 | none | - |
| 2 | m | 18 (`6e`) | 2 | Z R_D ⊕ (Z/2)^2 | -14: 1..1 | e.g. x = 2w^2(w^2+2), on E^(-2) | Q(√-2) |
| 3 | m-D | 19 (`6f`) | 1 | Z R_D ⊕ (Z/2)^2 | -10/3: 1..1 | none | - |
| 4 | m-S-D | 20 (`6d`) | 2 | Z R_D ⊕ (Z/2)^2 | -10/3: 1..1 | e.g. x = -2, on E^(-1) | Q(i) |
| 5 | m+S+D | 18 (`6g`) | 2 | Z R_D ⊕ (Z/2)^2 | -17/3: 1..1 | e.g. x = -w^2(w^2-1), on E^(-2) | Q(√-2) |

*E^(d) is the quadratic twist d y^2 = x(x + B1A2)(x + A1B2), and a point of it gives the point (x, √d·y) of E over Q(√d)(w). In cases 2, 4, 5, E^(d)(Q(w)) = Z H ⊕ (Z/2)^2 for the d shown, and E^(d')(Q(w)) has rank 0 for the other d' in ⟨-1, 2, 3⟩. Hence E(Q̄(w)) ⊗ Q = Q R_D ⊕ Q H, with H anti-invariant under Gal(Q(√d)/Q).*

*Proof.*
- **Upper bound for the rank over Q.** At w1 the Gusić-Tadić criterion holds (arXiv:1409.7189, Theorem 1.1, for full 2-torsion). The script checks a sufficient form: the values at w1 of -1, of the constant primes and of every irreducible factor of the products of root differences are independent modulo squares. So specialisation at w1 is injective, and the PARI 2-descent bound 1 bounds the rank over Q(w).
- **Lower bound.** R_D has infinite order, because its specialisation has positive canonical height.
- **Torsion.** Specialisation is injective and E_{w1}(Q) has torsion of order 4. This forces (Z/2)^2, which E contains.
- **Primitivity of R_D.** At three certified points w1, Sage's full saturation (mwrank) finds index 1 for ⟨R_D(w1)⟩. If R_D = kG + t with |k| >= 2, then R_D(w1) - t(w1) would be divisible by k in E_{w1}(Q).
- **Geometric rank.** By Shioda-Tate, the rank is ρ(Y) - 2 - Σ(m_v - 1), with the fibre types of `PART2.md` §3.2 (4 I4 + 4 I2 or 2 I4 + 8 I2). Here ρ(Y) is ρ of the six-square K3 of the unique |T| = 6 character in W (`normal_forms.txt`; refereed values, `reviews/picard-k3`).
- **Second generator.** In cases 2, 4, 5 the search found points on E^(d) (several, differing by torsion and sign; one is listed). Saturation at three certified fibres gives index 1, so H is primitive in E^(d)(Q(w)) modulo torsion. R_D is invariant and H anti-invariant, so they are independent, and the geometric rank 2 forces both ranks to be exactly 1 and every other twist to have rank 0. The specialisation bounds confirm rank 0 directly for most d'.

∎ *(written proof with computer-algebra certificates (`sevenline_mw_case{1..5}.out`); PARI `ellrank` upper bounds and mwrank saturation are rigorous; independently refereed as a statement about the Jacobians, `reviews/quotients-part3/REPORT.md` §1.)*

Not covered: whether E(Q(√d)(w)) contains halves of R_D ± H, which would make the index of ⟨R_D, H⟩ in the geometric group a power of 2 greater than 1. The lift tests in 1.3 cover only the combinations listed there.

### 1.3 Sections: branch numbers, classes, locality

(`sevenline_mw_case*.out`, part (e).)

| case | section | field | T(R) a square | b | genus of lift | class / obstruction |
|---|---|---|---|---:|---|---|
| 1-5 | R_D | Q | yes | 2 | 0 | lies over the degenerate line D = 0 (in case 4, g1 and g2 have the same odd part w^2 - 1/2) |
| 1, 3, 4 | 3R_D, 5R_D, 7R_D | Q | yes | 6, 14, 26 | >= 2 | none needed (Faltings) |
| 2, 5 | 3R_D, 5R_D, 7R_D | Q | yes | 10, 26, 50 | >= 2 | none needed (Faltings) |
| 2, 5 | ±R_D ± 2H | Q(√-2) | yes | 6 | >= 2 | not defined over Q |
| 2, 5 | ±R_D ± 4H, 3R_D ± 2H, 3R_D ± 4H | Q(√-2) | yes | 18, 14, 26 | >= 2 | not defined over Q |
| 4 | ±R_D ± 2H, ±R_D ± 4H, 3R_D ± 2H, 3R_D ± 4H | Q(i) | yes | 10, 34, 14, 38 | >= 2 | not defined over Q |

The sign of a multiple does not change T(R). In cases 1, 2, 3, 5 the sections of D over Q are exactly the odd multiples of R_D (Theorem 17), so the table is complete up to 7R_D; the exclusion is checked for the listed multiples only. In case 4 the rows concern lifts of the image curves q^2 = T(R) on the cubic model, not sections of D (which has none over Q). No section with b <= 4 other than the degenerate one appeared, so no obstruction class had to be computed. A section defined over Q(√d) but not over Q has a lift whose rational points lie in its intersection with the conjugate curve, a finite set.

*(Computer algebra, exact. An earlier run of the script lost the two forced branch points of g1 over Q(√d) and printed b = 4 for R_D ± 2H. That was a string-conversion bug, fixed before any claim; the corrected value is 6.)*

### 1.4 Corollary 18 (the known board and sections)

**Corollary 18.** *In each of the five fibrations, Bremner's point lies on no section of the genus-one fibration φ_u defined over any number field.*

*Proof.* Let R0 in E_{w0}(Q) be the image of Bremner's point on its fibre (w0 is rational in all five cases), under the map D -> E, (q, r, s) -> (q^2, qrs), which is defined over Q. Map a hypothetical section through Bremner's point to E; this gives P over a finite Galois extension L/Q with P(w0) = R0. Every σ in Gal(L/Q) fixes w0 and R0, so (σP)(w0) = R0. Hence Tr P = Σ σP lies in E(Q(w)) and specialises to [L:Q]·R0. By Theorem 17, Tr P = n R_D + t, so [L:Q]·R0 - n R_D(w0) is torsion. But R0 and R_D(w0) are independent, exactly: reduction onto the 3-part of E(F_l) at l = 11, 53 (cases 1, 3, 4: the same pencil at (1:0:1) and the same fibre) and l = 19, 43 (cases 2, 5) gives F_3-rows of full rank (`sevenline_mw_exact.out`; the referee's certificates, `reviews/quotients-part3/REPORT.md` §2, agree). ∎

*(Written proof with exact certificates; independently refereed.)*

## 2. The known board as a guide (task 2)

On each of the five quotients the lowest curves through Bremner's image are as follows.
- **Fibre.** The fibre of φ_u through Bremner's image has genus 1 on Y and lifts to X_7b with genus 5 (`PART2.md` §3.2; `prior/squares/REPORT.md` A2).
- **Sections.** No section through Bremner's image exists, over any field (Corollary 18).
- **Bisections.** A bisection through Bremner's image that is rational over Q comes from a double cover C: z^2 = δ(w) of the base with δ(w0) a square. Then E(Q(C)) ⊗ Q = E(Q(w)) ⊗ Q ⊕ E^δ(Q(w)) ⊗ Q, and the bisection passes through Bremner's point only if R0 lies in the span of R_D(w0) and P(w0) for P in E^δ(Q(w)).

`sevenline_mw.sage CASE sections`, part (g), runs over δ = c·g, with g a product of at most two irreducible bad-fibre factors (total degree <= 4) and c the square class of g(w0):

| case | twists | rank 0 (certified) | rank <= 1, no point found | rank exactly 1 |
|---|---:|---:|---|---|
| 1 | 15 | 15 | - | - |
| 2 | 21 | 17 | -434(w-1), 51w(w+1), 4422(w^2+1)(w^2+2) | 2(w^2+1) |
| 3 | 15 | 13 | 5187(w^2-1), 40967(w^2-3)(w^2+1) | - |
| 4 | 15 | 14 | 53707737(w+1)(w^2-2) | - |
| 5 | 28 | 26 | -2(w-1) | 2 - w^2 |

The two rank-one twists are the classes of g1 = (w^2+1)/(2w^2) and g1 = (2-w^2)/w^2 respectively. On the conic C1: z^2 = δ(w), g1 is a square, so a D-bisection over C1 lifts to X_7b as the double cover given by sqrt(g2) alone. This is the most favourable shape for a low-genus lift.
- R_D(w0), P(w0), R0 are independent, exactly (reduction onto the 3-part at l = 19, 43, 113; `sevenline_mw_exact.out`, and the referee's certificates in `reviews/quotients-part3/REPORT.md`), so **Bremner's point lies on no bisection over C1**. *(Refereed.)*
- The D-bisections (2a+1)R_D + 2bP' over C1, with |2a+1| <= 3 and 1 <= |b| <= 3, have b = 16, 32, 64, 80, 144, 160 (`sevenline_mw_g1cover_case{2,5}.out`). Their lifts (double covers of C1 branched at b points) have genus b/2 - 1 >= 7.

Not done: trisections (cubic base changes split at w0), the pencil φ_v at the second Q4 crossing, and the seven undetermined twists.

## 3. Higher bidegrees in the normal form of `7b` (task 3)

`normal_form_census2.py` covers the graphs b = f(a) (bidegree (2,1)) and a = g(b) (bidegree (1,2)), with f, g of degree exactly 2 and integer coefficients in [-7, 7], up to sign and common factor. This is 5,540,960 curves per mode, in the model of `PART2.md` Proposition 12 (P = p(a)^2, Q = q(b)^2, radicands F1, F2).
- Each graph is isomorphic to its parameter line, so the branch number is the number of odd points of F1, F2 on P^1.
- A lower bound for it is computed modulo 10007 and 10009. Reducing a binary form can only merge its odd roots, and the bound was checked against the exact count on 796 random curves.
- **Every one of the 11,081,920 curves has b >= 5** (`normal_form_census2_B7.out`), so none lifts to genus <= 1 and no filter (Theorem F, Proposition 13, Lemma F) was needed. *(Computer algebra, exact modular counts.)*

Bidegree (2,2) curves have arithmetic genus 1. A smooth one lifts to genus 1 only if b = 0, which is an identity problem rather than a census problem; this was not run.

## 4. All eight configurations (task 4)

`normal_forms.py` (output `normal_forms.txt`) takes each configuration, finds its degree-four seven-line K3 quotients with `sevenline_k3.py` (which now accepts canonical names; outputs `sevenline_k3_{7b,7d,7g,7a}.txt`), and computes the normal form below.

**Proposition 19 (normal forms).** *Let Y be a degree-four seven-line K3 quotient of X_A with Q4 crossings P1 (lines a1, a2, M) and P2 (lines b1, b2, M). Put pt = (a1 - P a2) x (b1 - Q b2). Every cell is a bilinear form in (P, Q), and the seven cells are rational squares up to a common factor iff*

    k1 P,  k2 Q,  k3 (P - P_M),  k4 (Q - Q_M),  k5 c1(P, Q),  k6 c2(P, Q)

*are squares, where c1, c2 are the two cells off the lines through P1, P2. These are the square-free parts of a1a2, b1b2, M a2, M b2, c_i a2 M b2. The constants and forms are:*

| config | M | P, Q | conditions (besides P, Q) | ρ(Y) |
|---|---|---|---|---:|
| `7a` | m (three Q4 points) | (m-S-D)/(m+S+D), (m-S+D)/(m+S-D) | 2(P+1), 2(Q+1), PQ+2P+1, PQ+2Q+1 | 20 (`6k`) |
| `7a` | m+D | (m-S+D)/(m+S+D), (m-D)/m | 2(P+1), 2-Q, P+Q-1, PQ-P+1 | 20 (`6c`) |
| `7a` | m-S+D | m/(m+S-D), (m+D)/(m+S+D) | 2P-1, 2Q-1, 4PQ-4P+1, 2PQ-2P+Q | 19 (`6b`) |
| `7b` | m+S-D | (m-S-D)/(m-D), (m+S)/(m+S+D) | 2-P, 2Q-1, PQ-P+1, 2PQ-2P-2Q+3 | 19 (`6h`) |
| `7b` | m | (m-S-D)/(m+S+D), (m-D)/(m+D) | 2(P+1), 2(Q+1), 2(PQ-P+2Q), PQ-P+3Q+1 | 18 (`6e`) |
| `7b` | m-D | (m-S-D)/(m+S-D), m/(m+D) | 2(P+1), 2Q-1, -2(PQ-P-3Q+1), -(PQ-P-Q) | 19 (`6f`) |
| `7b` | m-S-D | (m-D)/(m+S-D), m/(m+S+D) | 2P-1, 2Q-1, 2PQ+P-2Q, P+Q-1 | 20 (`6d`) |
| `7b` | m+S+D | (m-S-D)/m, (m+S-D)/(m+S) | 2-P, 2-Q, -(PQ-P-Q), PQ-P-3Q+4 | 18 (`6g`) |
| `7c` | m-S+D | m/(m+S-D), (m+D)/(m+S+D) | 2P-1, 2Q-1, 4PQ-4P+1, P+Q-1 | 19 (`6f`) |
| `7c` | m | (m-S-D)/(m+S+D), (m-S+D)/(m+S-D) | 2(P+1), 2(Q+1), PQ+2Q+1, P+Q+2 | 19 (`6j`) |
| `7c` | m+S+D (three Q4 points) | (m-S-D)/m, (m-S+D)/(m+D) | 2-P, 2-Q, PQ-4Q+4, PQ-P-3Q+4 | 20 (`6o`) |
| `7d` | m | (m-S)/(m+S), (m-D)/(m+D) | 2(P+1), 2(Q+1), PQ-P+3Q+1, -(PQ-P-Q-3) | 19 (`6l`) |
| `7d` | m+S | (m-S)/m, (m+S-D)/(m+S+D) | 2-P, 2(Q+1), -2(PQ-P-3Q+1), 2(PQ-P-Q+3) | 19 (`6m`) |
| `7e` | m | (m-S)/(m+S), (m-S+D)/(m+S-D) | 2(P+1), 2(Q+1), PQ+3P-Q+1, -2(P-2Q-1) | 18 (`6n`) |
| `7e` | m+S | (m-S)/m, (m+S-D)/(m+S+D) | 2-P, 2(Q+1), PQ-Q+1, -2(PQ-P-3Q+1) | 20 (`6o`) |
| `7e` | m+S-D | (m-S+D)/m, (m+S)/(m+S+D) | 2-P, 2Q-1, PQ+2Q-2, -(PQ-P-4Q+3) | 19 (`6m`) |
| `7f` | m (three Q4 points) | (m-S)/(m+S), (m-S+D)/(m+S-D) | 2(P+1), 2(Q+1), PQ+3P-Q+1, PQ-P+3Q+1 | 20 (`6p`) |
| `7g` | m+S+D | (m-S+D)/(m+D), (m+S-D)/(m+S) | 2-P, 2-Q, -(3PQ-4P-4Q+4), -(2PQ-2P-3Q+2) | 18 (`6n`) |
| `7h` | m+S+D | (m-S+D)/(m+D), (m+S-D)/(m+S) | 2-P, 2-Q, -(2PQ-3P-2Q+2), -(2PQ-2P-3Q+2) | 20 (`6p`) |

*In all 19 cases X_A -> Y is étale outside the Q4 points above the Q4 crossings: eight above two crossings, or twelve above three crossings for `7a` (M = m), `7c` (M = m+S+D) and `7f`. With P = k1 p^2, Q = k2 q^2 the two bilinear conditions define Y, and the two linear ones are the remaining square roots g1, g2.*

*(Computer algebra, exact (sympy), including a GF(2) check that the six products span the same square classes as all c·a2. The ramification statement is Proposition 11(a), with its written proof, checked per case by `special_points`. ρ(Y) = ρ of the |T| = 6 character is a written argument: H^{2,0} lies in that eigenspace. For the three-Q4 cases the normal form uses two of the three crossings; the two field generators g1, g2 also suffice there, since W = ⟨P, Q, ε1, ε2⟩ in every case.)*

The `7b` rows reproduce `PART2.md` Proposition 12 and its table of normal forms.

**Not done.** Mordell-Weil groups and the lift test for the 14 quotients of the other configurations, and the hexagon identities for `7h`, `7f`. The latter need the Kummer map of J(y^2 = x^6 - 1) onto the hexagon arrangement and the addition law of E0: y^2 = x^3 + 1 with its order-3 automorphism, the analogue of `translate_7g.sage`.

## 5. Corrections to `PART2.md`

Applied, following `reviews/quotients-part2/REPORT.md`:
1. **Branch locus.** "Two 1/4(1,1) points" is replaced by eight Q4 points above two plane crossings. Proposition 11(c) is stated for normalised pullbacks of curves not contained in the zero or polar locus of g1, g2. The K3-model paragraph now uses the Stein base: each plane-pencil value gives two base values, and the branch locus is the odd-multiplicity components. The "third fibration" bullet is weakened accordingly.
2. **Proposition 12.** It is now a bijection of boards up to scaling, with Q ≠ 1 ⟺ D ≠ 0, the inverse formulas, root signs, and the 17 degenerate lines.
3. **Case 1.** The p0 = 7 condition is replaced by the p = 11 certificate, and primitivity (height 1/2) is added. Z0 is a section of E, not of D. The rank-1 consequences are stated, and branch counts are limited to the tested multiples.
4. **Census.** The plane degree is at most 8, not 16, and the four hits lie over S + D = 0.
5. **Translates.** "The only identities" and "exactly" are removed, and the referee's affine identity for Proposition 16 is recorded.
6. **Census headings.** They now read nine configuration/equation pairs, eight distinct equations.

Further changes found here:
- §3.2 said 8 classes of degree-8 seven-line K3 quotients of `7b`. The old `sevenline_k3_7b.txt` was cut at 8192 bytes; the full enumeration has 30 K3 classes (each also ramified over two A1/A3 crossings) and 4 Enriques classes. Both the file and the text are corrected.
- The §3.2 table now gives the exact geometric ranks 1, 2, 1, 2, 2.

## 6. For the Campedelli track: Proposition 13

**Proposition 13 (constant classes are local obstructions; `PART2.md` §4).** *Let Γ be a curve over Q, and suppose an even product of cells restricts to c·h^2 on Γ, with h in Q(Γ) and c in Q* not a square. Then, at every place v of Q where c is not a square in Q_v, no Q_v-point of Γ outside the zeros and poles of h and of the cells lifts to a Q_v-point of X_A. For c < 0 this includes the real place.* At a point of the lift all cells are λ times squares for one λ, so an even product of them is a square.

*(Written proof; refereed with the caveat that it applies on a rational branch, or wherever the identity can be evaluated: `reviews/quotients-part2/REPORT.md` §5.)* The classes met so far are -1 and -2 (real place) and 2 (2-adic), all in ⟨-1, 2, 3⟩ as Theorem F predicts.

## 7. Statements for Lean

1. **Normal forms (Proposition 19).** For each of the 19 rows: a polynomial identity cell(pt(P, Q)) = bilinear form, and the square-free parts of six products. These are finite polynomial identities.
2. **Gusić-Tadić certificates.** At w1 (table of Theorem 17) the listed rationals are independent modulo squares: a finite valuation-parity matrix over GF(2). Specialisation injectivity, PARI's rank bound and saturation enter as named hypotheses.
3. **The trace argument of Corollary 18** is an abstract lemma. Let φ: G -> H be a homomorphism of abelian groups with a compatible action of a finite group Γ, and let x in H be Γ-fixed with x = φ(g). Then |Γ|·x = φ(Σ γg), and Σ γg lies in G^Γ.
4. **Census certificates.** Per curve, the modular odd-root count at one prime; the format suits `decide` only in small batches.

## 8. Next

Ordered by expected value:
1. **The pencils φ_v** (at the second Q4 crossing) of the five `7b` quotients. Same script with the roles of P1, P2 exchanged; Corollary 18's argument applies once the Q-rank is known.
2. **Trisections through Bremner's image**, and the seven undetermined bisection twists (larger searches, more specialisation points).
3. **An exact independence certificate** for R0 and R_D(w0) in cases 2, 5, by reduction modulo small primes as the referee did for case 1.
4. **Mordell-Weil groups of the 14 quotients of `7a`, `7c`-`7h`** (Proposition 19 coordinates), with the lift test. No known rational point there; target: sections with b <= 4.
5. **Hexagon identities for `7h`, `7f`** (section 4).
6. **Bidegree (2,2) identities** in the `7b` normal form.

## 9. Reproduction

From this folder. Each `sevenline_mw.sage` run takes seconds to a few minutes; each census slice runs in under 30 minutes, single-threaded.

| Command | Output |
|---|---|
| `sage sevenline_mw.sage CASE sections` (CASE = 1..5) | `sevenline_mw_case{CASE}.out` |
| `sage sevenline_mw.sage 2 g1cover 2`, `sage sevenline_mw.sage 5 g1cover -1` | `sevenline_mw_g1cover_case{2,5}.out` |
| `python normal_form_census2.py {b_of_a,a_of_b} 7 PART NPARTS` (slices 0/2, 1/4, 3/4) | `normal_form_census2_B7.out` |
| `python normal_forms.py all` | `normal_forms.txt` |
| `python sevenline_k3.py {7b,7d,7g,7a}` | `sevenline_k3_{7b,7d,7g,7a}.txt` |

Exact arithmetic throughout, except PARI heights (38 digits). `normal_forms.py` needs sympy; `normal_form_census2.py` needs python-flint.
