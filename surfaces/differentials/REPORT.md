# Symmetric differentials on the seven- and eight-square surfaces

Track `carlson`, second task. Coordinates and names as in `surfaces/invariants/NAMES.md`: a square is
(m : S : D), cell (i, j) carries ℓ_c = m + iS + jD, X_A is the surface of squares with the cells of A square,
π : X_A → P² the quotient by G_A = {±1}^A/±1, X̃_A the minimal resolution (blow-up of the 2^(k−4) nodes over
each triple point of A).

## 1. Outcome

- **Clean negative result (Theorem 4).** No seven- or eight-square surface (`7a`..`7h`, `8a`..`8c`) carries a
  symmetric m-differential regular on its minimal resolution for 1 ≤ m ≤ 8, in any character of the covering
  group. So the route "explicit regular differential ⇒ every rational curve is an integral curve of a plane
  web", which settles the nine-square surface (Carlson), has nothing to start from in degree ≤ 8 for seven or
  eight squares. Status: **computer algebra only** (exact linear algebra modulo a prime; a zero is a proof by
  Lemma 3), on a criterion proved in §2 (Lemma 1, **written proof, unrefereed**) and validated on the nine-square
  surface against Carlson's ω₄ and the independent scan of his repository (§3).
- **Off the nodes** (poles allowed along the exceptional curves, the largest twist that can still kill curves)
  the spaces are zero for m ≤ 8 except three explicit trivial-character quartics: one on `7a`, two on `8a`, one
  on `8c` (and their products at m = 8), lifted to Q and checked exactly (§5). Their webs are new (not
  Carlson's); their integral lines are cell lines and, on `7a`, D = 0.
- **`8a`: Theorem 6** (§7, **written proof, unrefereed**, on exact computer algebra). The resultant of the two
  `8a` webs is cell lines times one curve of degree 12 that is not an integral curve. Hence every rational curve
  on the resolved `8a` other than the exceptional curves meets them at least 4 times (sharp: the degenerate
  conics), and **the node-branched double cover Z of `8a` contains no rational curve at all**.
- **Twists (§6).** Negative twists vanish identically in this range; logarithmic poles along the released lines
  give large spaces (upper bounds tabulated) but only control curves almost disjoint from those lines (such
  rational curves lift to the surface with one more square), so they were not pursued further.
- **Riemann–Roch (§7).** On Z (K² = 256 > c₂ = 224) the Euler-characteristic count first guarantees sections at
  m = 22 (920 at m = 22: 736 invariant, 184 anti-invariant); explicit invariant quartics exist already at m = 4. On X_7 and on `8b`, `8c`
  no degree is forced (χ < 0 for every m).
- Item 5 of the task (the genus-one filter on the nine-square surface) is `carlson/GENUS-ONE-FILTER.md`.

## 2. The criterion

**Lemma 1 (eigen-decomposition and regularity).** Let A be a set of k ≥ 7 cells, T ⊆ A of even size, m ≥ 1.
Put P_c = ⌊(m+1)/2⌋ for c ∈ T, P_c = ⌊m/2⌋ for c ∈ A∖T, and a = Σ_{c∈A} P_c − 2m − |T|/2.

(a) Every rational section of S^mΩ_{X_A} is uniquely a sum of χ_T-eigensections over the even subsets T of A
(χ_T(ε) = ∏_{c∈T} ε_c), and it is regular on X̃_A (resp. on the smooth locus X_A^reg = X_A minus the nodes)
iff each eigensection is.

(b) The χ_T-eigensections are exactly ω = (∏_{c∈T} z_c) · N(x; x × dx) / ∏_{c∈A} ℓ_c(x)^{P_c} with N a rational
function on A³ × A³, homogeneous of weight a + 2m, depending on dx only through w = x × dx and of degree m in
w. Such ω is regular on X_A^reg iff N is a polynomial, i.e. an element of (Q[x, w]/(x·w)) of bidegree (a, m)
(so ω = 0 if a < 0), satisfying

(L) for each c ∈ A, in a chart L0 = 1 with f = ℓ_c/L0 and a second affine coordinate s, writing
N(x; x × dx) = Σ_j N_j(f, s) df^j ds^{m−j}:
ord_f N_j ≥ P_c − ⌊j/2⌋ if c ∉ T, and ord_f N_j ≥ P_c − ⌊(j+1)/2⌋ if c ∈ T (j = 0, …, m).

(c) Such ω is regular on X̃_A iff moreover, for every grid line {P, M, Q} ⊆ A (M the middle cell):

(E) in the chart ℓ_{c0}(x) = 1, ℓ_P(x) = t², ℓ_Q(x) = t²s² (c0 ∈ A any cell off the grid line), writing
N(x; x × dx) = Σ_k N_k(t, s) dt^{m−k} ds^k: ord_t N_k ≥ 2(P_P + P_M + P_Q) − |T ∩ {P, M, Q}| for every k.

No condition is attached to the released lines or to the double points: there ω has no pole by (b) and X_A is
smooth.

*Proof.* (a) G_A acts on X_A and, by uniqueness of the minimal resolution, on X̃_A; the projectors
|G_A|⁻¹ Σ_g χ_T(g) g preserve regularity on every G_A-stable open set.

(b) By Kummer theory k(X_A) = ⊕_T k(P²)·f_T with f_T = ∏_{c∈T} z_c / z_{c′}^{|T|} (any c′ ∈ A), and since π is
generically étale, S^mΩ ⊗ k(X_A) = k(X_A) ⊗ S^mΩ_{k(P²)}; so the χ_T-part is f_T·π*η with η a rational section
of S^mΩ_{P²}. Rational sections of S^mΩ_{P²}(d) are N(x; x × dx)/(form) with N as stated: a tensor in (x, dx)
that is invariant under dx ↦ dx + λx is a polynomial in x and the 2×2 minors w = x × dx (first fundamental
theorem for the unipotent radical of GL₂ acting on 3 × 2 matrices), and the only relation is x·w = 0. Writing
f_T π*η in the stated form fixes the weight, hence a. Regularity at the generic point of a prime divisor R:
- if π(R) is not one of the lines of A, π is étale there and ∏_{c∈T} z_c/z_{c′}^{|T|} is a unit for a suitable
  c′ (one with ℓ_{c′} ≠ 0 on π(R)); so ω is regular there iff N/∏ℓ_c^{P_c} is, iff N has no pole along π(R);
- if π(R) = L_c, c ∈ A: take L0 = ℓ_{c′}, c′ ∈ A∖{c}. Then w = z_c/z_{c′} is a uniformiser at R with w² = f,
  the other z_d/z_{c′} are units, ds and dw form a basis of Ω there, and df = 2w dw. The coefficient of
  dw^j ds^{m−j} has valuation [c ∈ T] + 2(ord_f N_j − P_c) + j; it is ≥ 0 iff (L) holds. The condition does
  not depend on L0 or s (multiplying f by a unit changes the basis triangularly, as in Carlson's §3.3).
The case j = m of (L) gives ord_f N_m ≥ 0, and every bound in (L) is ≥ 0, so N has no pole in codimension 1
and is a polynomial (a section of the locally free sheaf S^mΩ_{P²}(a + 2m) on the smooth P²). X_A^reg is smooth
(the local rings over a point of at most two lines of A, or of three concurrent lines not all in A, are regular:
Carlson's Lemma 2.2(2), with the released forms units or local coordinates), so a section regular in codimension
1 is regular (Hartogs for locally free sheaves on a normal variety).

(c) X̃_A is smooth; besides the divisors of (b) its prime divisors are the exceptional curves E_q. Let q lie
over the triple point of {P, M, Q} ⊆ A and put y_d = z_d/z_{c0}, rational functions on X_A. As
y_d² − y_d(q)² = (ℓ_d − ℓ_d(q))/ℓ_{c0} lies in (y_P², y_Q²) for every d (ℓ_d/ℓ_{c0} is affine in A = ℓ_P/ℓ_{c0},
B = ℓ_Q/ℓ_{c0}), the maximal ideal of q is (y_P, y_Q, y_M) with y_M² = (y_P² + y_Q²)/2. In the chart y_P ≠ 0 of
the blow-up, t = y_P, s = y_Q/y_P, r = y_M/y_P with r² = (1 + s²)/2; E_q = {t = 0}, t is a uniformiser at the
generic point of E_q, (t, s) are local coordinates there (r ≠ 0 generically), and A = t², B = t²s². The
coefficient of dt^{m−k} ds^k of ω is (∏_{d∈T} y_d)·N_k(t, s)/∏_d ℓ_d^{P_d}(t, s). Its valuation along E_q is
|T ∩ {P, M, Q}| (from y_P = t, y_Q = ts, y_M = tr; the other y_d are units) + ord_t N_k − 2(P_P + P_M + P_Q)
(ℓ_P = t², ℓ_Q = t²s², ℓ_M = t²r², the other ℓ_d are units). So ω is regular along E_q iff (E) holds; the
condition is the same at all 2^(k−4) nodes over the triple point. ∎

Two consequences used below.

**Corollary 2 (rational curves).** If ω ≠ 0 is regular on X_A^reg with order ≥ −p_q along E_q (p_q ≥ 0 the pole
order), and C ⊂ X̃_A is an irreducible curve of geometric genus 0, not an E_q and not over a line of A, with
Σ_q p_q (C·E_q) < 2m, then ν*ω = 0 on the normalisation and π(C) is an integral curve of the web N(x; T_x) = 0.
In particular every rational curve on X̃_A disjoint from the exceptional curves is such an integral curve.
*Proof.* ν*ω is a section of S^mΩ_{P¹}(Σ p_q ν*E_q) = O(−2m + Σ p_q C·E_q), negative; then as in Carlson's
Proposition 5.1. ∎

**Lemma 3 (the computation is a proof).** For fixed (A, T, m) the conditions (L), (E) are linear in the
coefficients of N; as functions of the chart coordinate s they are polynomial identities of degree ≤ a + m in
the line charts (x is affine in s there) and ≤ 2a + 3m in the node charts (x has degree 2 in s, w degree 3).
Imposing them at a + m + 1, resp. 2a + 3m + 1, distinct integer values of s is therefore equivalent. The
resulting rational matrix has entries in Z[1/δ] with δ a product of small chart determinants; modulo a prime
p ∤ δ, its rank can only drop, so the kernel dimension modulo p is an upper bound for the dimension over Q;
imposing a subset of the conditions also gives an upper bound. A zero computed this way is a proof; a non-zero
bound is made exact by an explicit rational solution. Characters in one orbit of the stabiliser of A in the
8 board symmetries give isomorphic spaces. ∎

## 3. Validation on the nine-square surface

The same code, run on `9a` (all nine cells), reproduces the independent scan of Carlson's repository
(`m3_verification/p18_retest/`, linear algebra modulo 10⁹ + 7 with another implementation) exactly, orbit sums
over the 256 characters (51 orbits):

| m | Σ dim off the nodes (ours / theirs) | Σ dim regular on Ṽ (ours / theirs) |
|---|---|---|
| 2 | 0 / 0 | 0 / 0 |
| 3 | 1 / 1 | 0 / 0 |
| 4 | 16 / 16 | 1 / 1 |
| 5 | 12 / 12 | 0 / 0 |
| 6 | 226 / 226 | 0 / 0 |

and `validate.py` checks that Carlson's ω₄ (trivial character, m = 4; 440 unknowns, dimension 6 off the
nodes) satisfies every line and node condition, so the regular space there is exactly ⟨ω₄⟩. It also checks
that Carlson's numerator is m times Ñ′ = ⅓·x·(∇A(w) × ∇B(w)) modulo x·w (A = c₁(c₁² − c₀²), B = c₂(c₂² − c₀²)),
i.e. η₄ = Ñ′(x; x × dx)/∏_c ℓ_c has a simple pole along each of the nine lines (`carlson/GENUS-ONE-FILTER.md`,
Lemma 1). (**computer algebra only**, exact modulo the rank argument of Lemma 3.)

## 4. The dimension table

All characters, m = 1..6, every seven- and eight-square configuration (`scan.py`, prime 268435399;
`data/scan_78_m1-6.json` has one record per character orbit). Entry: **Σ dim regular on X̃_A / Σ dim regular
on X_A minus the nodes**, summed over all characters (with orbit multiplicities). All are upper bounds over Q
by Lemma 3; zeros are proofs; the three non-zero entries are realised by explicit rational forms (§5).

| config | characters (orbits) | m=1 | m=2 | m=3 | m=4 | m=5 | m=6 |
|---|---|---|---|---|---|---|---|
| 7a | 64 (24) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 1 | 0 / 0 | 0 / 0 |
| 7b | 64 (64) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 7c | 64 (40) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 7d | 64 (40) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 7e | 64 (64) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 7f | 64 (24) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 7g | 64 (36) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 7h | 64 (36) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 8a | 128 (72) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 2 | 0 / 0 | 0 / 0 |
| 8b | 128 (72) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| 8c | 128 (27) | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 1 | 0 / 0 | 0 / 0 |

**Theorem 4.** For every seven-square configuration `7a`..`7h` and every eight-square configuration `8a`..`8c`,
H⁰(X̃_A, S^mΩ) = 0 for 1 ≤ m ≤ 8. Off the nodes, H⁰(X_A minus nodes, S^mΩ) = 0 for 1 ≤ m ≤ 8 except for
m = 4 on `7a`, `8a`, `8c`, where it is the trivial-character space of dimension 1, 2, 1, and m = 8 on the same
three surfaces, where it is spanned by the products of the m = 4 forms (dimension 1, 3, 1).
(**computer algebra only**: exact linear algebra modulo a prime with the upper-bound argument of Lemma 3;
the dimensions 1, 2, 1 are exact by §5.)

**m = 7 and m = 8** (`data/scan_78_m7.json`, `data/scan_78_m8.json`; m = 8 run on the second machine): at m = 7
every entry is 0 / 0. At m = 8 every regular entry is 0; off the nodes the only non-zero entries are the trivial
character of `7a`, `8a`, `8c` with bounds 1, 3, 1, which equal the dimensions of the spaces of products of the
m = 4 forms (for `8a` the three products η₁², η₁η₂, η₂² are independent, since a non-trivial relation would
factor and make η₁, η₂ proportional), so these dimensions are exact and there is nothing new at m = 8. Running
times per configuration: about 30–70 s for seven squares and 2–5 min for eight squares (one core, m = 7, 8).

## 5. The three quartic differentials off the nodes

`analyze.py` lifts each space to Q (canonical echelon basis modulo two primes, CRT and rational
reconstruction) and re-checks the result exactly with sympy in the charts of Lemma 1: the line conditions hold
over Q, so the dimensions 1 (`7a`), 2 (`8a`), 1 (`8c`) are exact. The forms are
η = N(x; x × dx)/∏_{c∈A} ℓ_c², N of bidegree (6, 4) on `7a` and (8, 4) on `8a`, `8c`; their coefficients are in
`data/offnode_{7a,8a,8c}_m4.json`. Properties (**computer algebra only**, exact):

| config | dim | order along E_q (t-orders of dt⁴…ds⁴) | point factor of the incidence form of N | integral lines of the web |
|---|---|---|---|---|
| 7a | 1 | −2 at the four triple points of the rows j = ±1 and the two diagonals ([−2,−1,0,1,2]); 0 at the triple point of the column i = 0 | ℓ_{(0,1)} ℓ_{(0,−1)} | the seven cell lines of A and D = 0 |
| 8a | 2 | −2 at all six triple points (both basis forms) | ℓ_{(1,0)} | the eight cell lines of A |
| 8c | 1 | −2 at all four triple points | ℓ_{(±1,0)} ℓ_{(0,±1)} | the eight cell lines of A |

None of the three webs is Carlson's web (`web.py`: the incidence forms are not g(x)·F), and neither conic Γ± is an
integral curve of any of them. The pole order 2 = ⌊m/2⌋ along the exceptional curves is the largest the
criterion allows, so Corollary 2 only applies to curves meeting those exceptional curves rarely:

**Proposition 5.** Let A be `7a`, `8a` or `8c` and C ⊂ X̃_A an irreducible curve of geometric genus 0, not an
exceptional curve and not over a cell line, whose intersection number with the exceptional curves over the
pole triple points of the table is at most 3. Then the plane image of C is an integral curve of the web of
every form of §5 (for `8a`: of both basis forms). In particular a non-degenerate rational curve on X̃_7a whose
plane image avoids the four pole triple points, or on X̃_8a, X̃_8c avoiding all triple points, has plane image
an integral curve of an explicit quartic 4-web; among lines this leaves only cell lines and, on `7a`, D = 0.
(**written proof, unrefereed**, from Corollary 2 and the exact data above; for `8a` see the stronger Theorem 6.)

The known genus-0 curves of the other tracks live on surfaces without any such form: the hourglass conics on
`7f` and the quartic over Q(i) on `7d` (`surfaces/quotients/REPORT.md`, Theorem 7); Theorem 4 is consistent with
them (it forbids nothing there). Bremner's eight-square family on `8c` lies over Carlson's conic, where the lifts
have genus 1, so Proposition 5 does not apply to it.

## 6. Twisted and logarithmic variants

Which variants still say something about curves of genus ≤ 1, and what the scans give:

1. **Poles along the exceptional curves** (S^mΩ(pE), the orbifold condition at the nodes). The space with the
   largest allowed pole p = ⌊m/2⌋ is the off-node space of §4, so every such variant is contained in it: zero for
   m ≤ 7 except the three quartics of §5, whose pole order is already 2 (no smaller p occurs). Covered.
2. **Negative twists** S^mΩ(−jh) (and S^mΩ(−jh + pE)), h the hyperplane class of X_A ⊂ P^(k−1); the pull-back
   of a line of the plane is 2h. These are subspaces of the spaces of §4. The only candidates are the three
   quartics; `scan.py "7a 8a 8c" 4 … twist=1` lowers a by one, i.e. twists by the pull-back of a plane line
   (−2h), and gives 0 for every character (`data/scan_twist1_m4.txt`). The twist −h vanishes as well (argument of
   the referee, `reviews/differentials/REPORT.md`): a non-zero section of S^mΩ(−h + pE) times the k independent
   hyperplane sections z_c would give k independent off-node sections, but every off-node space of §4 has
   dimension < k for m ≤ 8. So there is **no** section of S^mΩ(−h + pE) for any p ≤ ⌊m/2⌋ and m ≤ 8 on any
   seven- or eight-square surface. Such sections are the ones that would kill genus-one curves (they force
   ν*ω = 0 on a genus-one curve with few node crossings); none exists in this range.
3. **Logarithmic poles along the released lines** D (the preimages of the lines of the released cells, where
   π is unramified): allow a pole of order ≤ j in the coefficient of df^j ds^(m−j). The scan imposes these
   conditions along every line and (E) at the nodes, but no condition at the finitely many points where D is
   not a normal-crossing divisor (two released lines through a triple point with a square third cell), so its
   numbers are **upper bounds** for the logarithmic spaces (`data/scan_78_log_m2-4.{json,txt}`):

   | config | m=2 | m=3 | m=4 |
   |---|---|---|---|
   | 7a | 51 | 299 | 991 |
   | 7b | 62 | 352 | 1132 |
   | 7c | 22 | 216 | 828 |
   | 7d | 81 | 433 | 1308 |
   | 7e | 40 | 300 | 1014 |
   | 7f | 75 | 422 | 1280 |
   | 7g | 74 | 428 | 1281 |
   | 7h | 94 | 503 | 1452 |
   | 8a | 3 | 5 | 25 |
   | 8b | 6 | 11 | 90 |
   | 8c | 10 | 50 | 269 |

   (Σ over characters of the dimension regular on X̃_A with logarithmic poles along D; mod-p upper bounds, not
   lifted to Q.) These spaces are large, but they control little: for a rational curve C with n points of the
   normalisation over D, ν*ω is a section of O(m(n − 2) + Σ p_q C·E_q), so it vanishes only when n ≤ 1 (n ≤ 2
   after a negative twist). And a rational curve on X_A meeting D_r in at most two points lifts to rational
   curves on the surface with the cell r added (the double cover z_r² = ℓ_r of C̃ is branched at most at those
   points); on `8a`–`8c` that surface is the nine-square surface, where Carlson's theorem leaves only the
   degenerate conics. **Decision:** the logarithmic variants along released lines (and, by the same count,
   along the eight coincidence lines) only see curves that are almost disjoint from D; they are not worth
   pursuing beyond this scan. The useful twists are 1 and 2 above, and they are exhausted for m ≤ 7.

## 7. The node-branched double cover of `8a`

Z → X_8a is the double cover branched exactly at the 96 nodes (`literature/MIYAOKA.md` §4; it exists because
the six triple points of `8a` form an even set). Z is smooth, K_Z² = 256 > c₂(Z) = 224.

**Riemann–Roch** (`rr.py`, exact; formula as in `nine/genus-one/REPORT.md` §2.2, node term §2.4):
χ(Z, S^mΩ_Z) = (m+1)/12·(64m² − 1408m + 480), which is negative for m ≤ 21 and positive from m = 22
(χ = 920 at m = 22, 3904 at m = 23). Splitting by the covering involution (96 fixed points): the invariant part
is χ(X_8a, S^[m]) (sections over X_8a minus the nodes) = 736 at m = 22 and the anti-invariant part 184; both are
negative for m ≤ 21. K_Z is the pull-back of an ample class, so T_Z is polystable and H² = H⁰(S^mT_Z ⊗ K_Z)* = 0
for m ≥ 3 (the slope argument of `nine/genus-one/REPORT.md` §2.5). **So the Euler-characteristic count first
guarantees symmetric differentials on Z at m = 22**, in both eigenspaces (explicit invariant ones exist from m = 4) (**written proof, unrefereed**; arithmetic exact).

**Explicit ones far below that degree.** The invariant sections of S^mΩ_Z are exactly the sections of S^mΩ over
X_8a minus the nodes (the cover is étale there, and a section on Z minus 96 points extends, Z being smooth). By
Theorem 4 this space is 0 for m ≤ 3 and 5 ≤ m ≤ 7, and **2-dimensional for m = 4**, spanned by the
two exact quartics of §5. So Z carries explicit symmetric 4-differentials (pulled back from X_8a), 18 degrees below
the Riemann–Roch threshold. They have poles of order 2 along the exceptional curves of X̃_8a; on Z they are
regular because the local double cover of a node is smooth (Lemma 3.3's first step in Carlson's paper). The
anti-invariant part (forms √F·φ with F the product of the six progression factors) was not computed; it needs
new code (√F is not a character of G_A).

**The resultant of the two webs** (the method of Bruin–Thomas–Várilly-Alvarado's Corollary 6.5). At x = (1 : a : b)
the web directions of η₁, η₂ are the roots of binary quartics G₁, G₂ in the slope (p : q) of the tangent line.
Their only common factor is the point factor a + 1 (the cell line ℓ_{(1,0)} = 0), and
Res_p(G₁/(a+1), G₂/(a+1)) = (b−1)⁸(b+1)⁸(a+1)⁴(a−b−1)⁸(a−b+1)⁸(a+b−1)⁸(a+b+1)⁸ · R₁₂(a, b), where the linear factors
are cell lines of `8a` and R₁₂ is a polynomial of degree 12, irreducible over Q (`resultant.py`,
`data/resultant_8a.txt`). R₁₂ = 0 is not an integral curve of either web: on the vertical lines a = 2 and a = 3,
R₁₂(a, b) is irreducible of degree 12 in b, and at its roots the integral-curve condition G_i(a, b; −∂R₁₂/∂a,
∂R₁₂/∂b) is non-zero for i = 1, 2 (`resultant_points.py`, `data/resultant_points_8a.txt`; Galois permutes the
geometric components of R₁₂ = 0 transitively and the webs are defined over Q, so no component is integral).

**Theorem 6.** (a) Every irreducible curve of geometric genus 0 on X̃_8a other than the 96 exceptional curves
meets their union at least 4 times (counted with multiplicity). (b) The node-branched double cover Z of `8a`
contains no rational curve.

*Proof.* (a) Let C be such a curve. Over the eight cell lines of `8a` every component has genus ≥ 1 (Carlson's
Lemma 6.1 with the seven other cells; `carlson/v7_lifts_7_8.py` gives genus 1 over three of them and more over the
rest), so C is not over a cell line. If Σ_q C·E_q ≤ 3, Corollary 2 (pole order 2) kills both η₁ and η₂ on C, so
the plane image Γ is an integral curve of both webs; Γ is not a vertical line (the only integral vertical line,
a = −1, is a cell line), so at a general point of Γ its slope is a common root of G₁/(a+1) and G₂/(a+1), Γ lies in
the zero set of the resultant, and Γ is a cell line or a component of R₁₂ = 0. Both are excluded. (b) The
pull-backs of η₁, η₂ to Z are regular (§7), so a rational curve on Z maps to an integral curve of both webs, i.e.
(as in (a)) to a curve over a cell line; but those curves have genus ≥ 1 and would be dominated by a rational
curve. ∎ (**written proof, unrefereed**, on exact computer algebra.)

Consistency: the 32 + 32 rational curves of X̃_8a over S = 0 and D = 0 (the degenerate conics) pass through two
nodes over each of two triple points of `8a`, so they meet the exceptional curves exactly 4 times; (a) is sharp
for them. On Z they lift to curves of genus 1 (a double cover of P¹ branched at four points), as (b) requires.
Theorem 6 says nothing about curves of genus 1.

## 8. Statements for Lean

Finite and exact; none is compiled here.
- **η₄ has simple poles.** Ñ(x; w) − m·Ñ′(x; w) = (x·w)·R(x; w) for an explicit polynomial R (bidegree (1, 3)),
  with Ñ′ = ⅓·x·(∇A(w) × ∇B(w)), A = c₁(c₁² − c₀²), B = c₂(c₂² − c₀²): one `ring` identity once R is printed
  (`validate.py` computes the reduction).
- **Dimension count of the ansatz.** dim (Q[x, w]/(x·w))_(a,m) = C(a+2, 2)·C(m+2, 2) − C(a+1, 2)·C(m+1, 2), and
  a = Σ_{c∈A} P_c − 2m − |T|/2 with the P_c of Lemma 1 (pure arithmetic; e.g. 440, 375, 480, 561, 120 for the
  validation cases).
- **The three quartics.** For each form of `data/offnode_*_m4.json` and each cell line of A, the divisibility of
  the chart coefficients N_j(f, s) by f^{bound} (polynomial identities with explicit quotients, `ring`); for each
  triple point the (R1) t-orders (rational-function identities after clearing the explicit denominator).
- **Riemann–Roch arithmetic** of §7: χ(Z, S^22 Ω) = 920, χ(X_8a, S^[22]) = 736, negativity for m ≤ 21
  (`norm_num` over a finite range plus the sign of a quadratic).
- The zero dimensions of Theorem 4 are ranks of large matrices modulo a prime; a Lean certificate would be a
  non-singular square submatrix of full column rank with its determinant non-zero mod p (large; not proposed now).

## 9. Reproduction

Python 3 with numpy, python-flint 0.9 and sympy 1.14 (the repository's `.venv` lacks numpy; any environment
with these three packages works). From this folder, single-threaded:

| Command | What | Time |
|---|---|---|
| `python3 -B validate.py` | ω₄ in the trivial-character space of `9a`, dimensions 6 / 1; Ñ ≡ m·Ñ′ modulo x·w | 1 min |
| `python3 -B scan.py 9a "2 3 4 5 6"` | §3: the comparison with Carlson's repository | 5 min |
| `python3 -B scan.py "7a 7b 7c 7d 7e 7f 7g 7h 8a 8b 8c" "1 2 3 4 5 6" out.json` | §4 table | 15 min |
| `python3 -B scan.py "<configs>" 7 out.json` | m = 7 | 4 min (seven), 12 min (eight) |
| `python3 -B analyze.py 7a "" 4 out.json` (also `8a`, `8c`) | §5: lift to Q, exact line checks, orders along E | 2–9 min each |
| `python3 -B web.py data/offnode_7a_m4.json [lines|conics]` | §5: comparison with Carlson's web, integral lines and conics | seconds |
| `python3 -B resultant.py` | §7: resultant of the two `8a` webs, integrality of its factors | see §7 |
| `python3 -B scan.py "7a 8a 8c" 4 out.json twist=1`, `… "2 3 4" out.json log` | §6 | 1 min, 15 min |
| `python3 -B rr.py` | §7 Riemann–Roch numbers | < 1 s |

Every rank is computed modulo p = 268435399 (`symdiff.P_DEFAULT`); outputs are in `data/`.

## 10. Next (ordered by expected value)

Continued in `PART2.md` (higher degree, the exact vanishing criterion, the webs of the quartics, state for
resumption).

1. **Referee Theorem 6** (`8a`): Lemma 1(c), Corollary 2 with pole order 2, the resultant factorisation and the
   point test (`resultant.py`, `resultant_points.py`); and the genus ≥ 1 of the curves over the cell lines.
2. **Anti-invariant differentials on Z** (`8a`): forms √F·φ (F the product of the six progression factors) are
   not covered by the character scan. Each one would be a third web on Z; Riemann–Roch forces them only at m = 22,
   but the invariant part showed sections far below that. A positive find would combine with Theorem 6.
3. **Higher degree on `7a` and `8c`** (one quartic each, no resultant yet): scan m = 9..12 on the second machine
   (each configuration about 1–10 min at m = 9, growing like m⁴); a second independent form would give a resultant
   and a Theorem 6 for that surface. Same scan for the other seven-square surfaces, where nothing exists up to 8.
4. **Lean**: the identity Ñ − m·Ñ′ = (x·w)·R and the exact line identities of the three quartics (§8).
5. Not recommended: logarithmic variants along released or coincidence lines (§6, item 3).

## References

- D. Carlson, aiXiv:2612.00004 (Lemmas 2.2, 3.2, 3.3, 3.5, 6.1; Proposition 5.1); verified in `carlson/REPORT.md`.
- N. Bruin, J. Thomas, A. Várilly-Alvarado, Algebra & Number Theory 16 (2022), 1377–1405 (Corollary 6.5).
- Carlson's repository, `experiments/research-pairing/round16_moonshot/m3_verification/p18_retest/`
  (github.com/drew2apps/magic-square-of-squares-lean), for the comparison of §3.
- This repository: `surfaces/invariants/` (names, invariants, §8 on the double cover), `literature/MIYAOKA.md`,
  `nine/genus-one/REPORT.md` (Riemann–Roch formulas), `surfaces/quotients/REPORT.md` (Theorem 7).
