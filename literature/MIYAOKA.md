# Miyaoka (2008) and the genus-1 degree bound on the magic-square surfaces

## Outcome

- **Source obtained and read in full.** Y. Miyaoka, *The Orbibundle Miyaoka-Yau-Sakai Inequality and an
  Effective Bogomolov-McQuillan Theorem*, Publ. Res. Inst. Math. Sci. (Kyoto) 44 (2008), no. 2, 403–417,
  doi:10.2977/PRIMS/1210167331 (received 31 Jan 2007, revised 18 Sep 2007; communicated by S. Mukai). Free PDF
  from the journal's own archive: https://www.kurims.kyoto-u.ac.jp/~prims/pdf/44-2/44-2-15.pdf (also EMS Press,
  https://ems.press/journals/prims/articles/2147). Peer reviewed. The formulas below were checked against the
  rendered page images, not only the text layer.
- **Remark G exists exactly as Carlson's repository says** (p. 408), including the summation signs that the
  text extractions lost.
- **The use made of it in `experiments/genus1_bound/` of
  https://github.com/drew2apps/magic-square-of-squares-lean is legitimate**, as far as we can check line by
  line: hypotheses met, intersection numbers right, worst case taken in the right direction. Our independent
  exact recomputation (`literature/miyaoka_bound.py`) reproduces **d ≤ 152** and the whole table
  D(0..12) = 4, 5, 6, 7, 7, 8, 9, 10, 11, 12, 12, 13, 14 for the nine-square surface. Status of G1-B:
  `written proof, unrefereed` (our check is a second AI reading, not a human referee), resting on Miyaoka's
  Theorem 1.3 (i) + Remark G (`written proof, independently refereed`, Remark G stated there without a
  separate proof; see §3 for why the printed proof covers it) and on Lemma G1-Z (`written proof, unrefereed`).
- **Important correction of the framing:** the bound does *not* use Theorem 1.1 or the hypothesis K^2 > c2.
  It uses only Theorem 1.3 (i), valid on every smooth surface of Kodaira dimension ≥ 0. The condition
  K_Z^2 > c2(Z) nevertheless reappears as the *asymptotic* condition for the method to bound curves that miss
  the nodes (§5).
- **Eight-square surface with 96 nodes:** the same machinery (the double cover exists by the same argument;
  K_Z^2 = 256 > c2(Z) = 224) bounds curves of genus 1 only when the total multiplicity S1 at the six kept
  triple points is small relative to the plane degree (S1/d below about 0.26; D(0..12) = 13, 16, 20, 24, 28,
  31, 35, 39, 43, 47, 50, 54, 58). It gives **no global degree bound**: survivors exist at every d we tried
  (up to 6400). Status `computer algebra / numerics only` for the scan.
- **Seven-square surfaces:** nothing, not even for curves missing the nodes, because K_Z^2 < c2(Z) for every
  configuration (best case 40 nodes: K_Z^2 = 32 < c2(Z) = 40).

## 1. Exact statements (verbatim; page numbers of the printed article)

**Abstract (p. 403).** "Let X be a minimal projective surface of general type defined over the complex numbers
and let C ⊂ X be an irreducible curve of geometric genus g. Given a rational number α ∈ [0, 1], we construct an
orbibundle Ẽ_α associated with the pair (X, C) and establish the Miyaoka-Yau-Sakai inequality for Ẽ_α. By
varying the parameter α in the inequality, we derive several geometric consequences involving the 'canonical
degree' CK_X of C. Specifically we prove the following two results. (1) If K_X^2 is greater than the
topological Euler number c2(X), then CK_X is uniformly bounded from above by a function of the invariants g,
K_X^2 and c2(X) (an effective version of a theorem of Bogomolov-McQuillan). (2) If C is nonsingular, then
CK_X ≤ 3g − 3 + o(g) when g is large compared to K_X^2, c2(X) (an affirmative answer to a conjecture of
McQuillan)."

**Theorem 1.1 (Uniform bound of the canonical degree), p. 404.** "Let X be a minimal projective surface of
general type defined over C and let C ⊂ X be an irreducible curve of geometric genus g. If K^2 = K_X^2 > c2 =
c2(X), then the canonical degree CK = CK_X of C is bounded by a(g − 1) + b, where a and b are functions of K^2
and c2. When C is not a smooth rational curve, we can choose the functions as follows:
a = (2K^2 + √(2(K^2)(3c2 − K^2))) / (K^2 − c2),
b = ((K^2)(3c2 − K^2) + c2 √(2(K^2)(3c2 − K^2))) / (2(K^2 − c2))."

**Corollary 1.2 (Uniformity of the number of rational/elliptic curves), p. 404.** "Let X be a minimal projective
surface of general type over C. If K_X^2 > c2(X), then the number of irreducible curves of genus ≤ 1 on X is
bounded by a function of K_X^2 and c2(X)."

**Theorem 1.3 (Orbibundle Miyaoka-Yau-Sakai inequality for the pair (X, C)), pp. 404–405.** "Let X be a surface
of non-negative Kodaira dimension (i.e., X is not a ruled surface) and let C be an irreducible curve of genus g
on it.
(i) If α is a real number with 0 ≤ α ≤ 1, then the inequality
(α^2/2)(C^2 + 3CK_X − 6g + 6) − 2α(CK_X − 3g + 3) + 3c2(X) − K_X^2 ≥ 0
holds.
(ii) Assume that C is not isomorphic to P^1 and that CK_X > 3g − 3. Then
2(CK_X − 3g + 3)^2 − (3c2(X) − K_X^2)(C^2 + 3CK_X − 6g + 6) ≤ 0.
(iii) Assume that K_X is nef and K_X^2 > 0 (i.e., X is a minimal surface of general type). Put x = CK_X/K_X^2,
σ = c2(X)/K_X^2, γ = (g − 1)/K_X^2, y^2 = −(C − xK_X)^2/K_X^2 (we have x ≥ 0, σ ≥ 1/3, γ ≥ −1, y^2 ≥ 0 by the
minimality of X, the Miyaoka-Yau inequality [10], the definition of the genus and the Hodge index theorem). If
C ≄ P^1 and x > 3γ, then we have the inequality
(1) (σ − 1)x^2 + (4γ + 3σ − 1)x − 2γ(3γ + 3σ − 1) ≥ (σ − 1/3) y^2.
When σ < 1 (i.e., c2(X) < K_X^2), the left-hand side P(x) of (1) is a quadratic polynomial in x with negative
leading coefficient, and hence x is bounded from above by the larger root R+(σ, γ) of P(x) or by 3γ:
(2) x ≤ max{3γ, R+(σ, γ)} = ((2 + √(6σ − 2))/(1 − σ)) γ + o(γ)."

"Theorem 1.1 is a direct consequence of the following [Theorem 1.3]" (p. 404).

**Corollary 1.4, p. 405.** "Let X be a surface with nef canonical divisor. If C is a nonsingular curve of genus
g ≥ 1 on X, then (3) CK ≤ 3g − 3 + √(3c2 − K^2) √(4g − 4 + 3c2 − K^2)/2 + (3c2 − K^2)/2".

**Remark G, p. 408 (the input of Carlson's G1-B).** "G. In the subsequent proof, we do not use the
irreducibility of C. Theorem 1.3 (i) stays true for reduced reducible curve C = Σ C_i if we define the genus
g = g(C) by g(C) − 1 = Σ (g(C_i) − 1)."

**Conventions, p. 408.** "All the surfaces will be non-singular and projective unless otherwise mentioned. […]
By the (geometric) genus of an irreducible curve, we mean the genus of its normalization."

Other remarks used for context: Remark A (p. 405): a smooth rational curve C with C^2 = −n on a minimal
non-ruled surface has CK = n − 2 ≤ 3c2 − K^2 − 5. Remark C (p. 406): "It is yet to be seen whether the
assumption [K^2 > c2] is really necessary or redundant." Remark D (pp. 406–407): for nonsingular C,
"CK_X ≤ 4g − 4 + 3c2(X) − K_X^2, regardless of the ratio σ"; "Curves with many ordinary double points are
technically the most difficult to deal with."

**Hypotheses, summarised.**
- Theorem 1.3 (i): X smooth projective, Kodaira dimension ≥ 0; C irreducible (reduced reducible allowed by
  Remark G, with g − 1 := Σ(g_i − 1)); any singularities of C; **no** minimality, **no** K^2 > c2.
- Theorem 1.3 (ii): additionally C ≄ P^1 and CK > 3g − 3 (irreducible).
- Theorem 1.3 (iii), Theorem 1.1, Corollary 1.2: X smooth **minimal** of general type, C irreducible; 1.1 and 1.2
  need **K^2 > c2**.
- No orbifold/singular-surface version is stated: the "orbibundle" is an auxiliary object on a ramified cover
  of a log-resolution of the pair (X, C); X itself must be smooth. Singular surfaces enter only through their
  resolutions (or, as in Carlson's note, through a smooth cover).

## 2. What Carlson's repository does with it

`experiments/genus1_bound/G1B_NOTE.md` (AI-written, "not read by a person", 2 Dec 2026). For an irreducible
curve C of geometric genus 1 on the resolution Ṽ of the nine-square surface V, with plane image Γ of degree d
and multiplicities m_P at the 8 triple points (S1 = Σ m_P, S2 = Σ m_P^2), it applies Theorem 1.3 (i) with
Remark G to the reduced, reducible curve D = Σ_{g ∈ G/Stab C} gC (all covering-group conjugates; each component
has genus 1) and to its lifts on two further smooth surfaces:

| surface | K^2 | c2 | 3c2 − K^2 | curve | C^2 | CK | g − 1 |
|---|---|---|---|---|---|---|---|
| Ṽ | 576 | 768 | 1728 | D | 256d^2 − N2/2 | 384d | 0 |
| Z (double cover of V branched exactly at the 256 nodes) | 1152 | 768 | 1152 | D_Z = Ψ^{-1}Γ | 512d^2 | 768d | r/2 ≤ N1/2 |
| Z' (Z blown up at the 256 points over the nodes) | 896 | 1024 | 2176 | D' | 512d^2 − N2 | 768d + N1 | r/2 ≤ N1/2 |

with N1 = 128·S1, N2 = 512·S2 (from D·E_x = 4m_P), S1 ≤ 3d (Bézout), S2 ≥ S1^2/8.

## 3. Line-by-line assessment

1. **Remark G applies to D.** D is reduced (distinct conjugates), possibly disconnected. We checked where
   irreducibility could enter Miyaoka's proof (§3, pp. 411–416): (a) s = number of singular points of C,
   blown up first — for reducible C this includes the points where components meet, nothing else changes;
   (b) the Euler number e(Ỹ ∖ (F + G)) = e − s used in c2(E_α) (p. 413) holds because F + G is a disjoint union of
   s trees, one over each singular point, independently of irreducibility; (c) the only place g enters is
   c2(E_α)/d = e − s + α(2g − 2) + … via (K + C̃)C̃ = 2g − 2 for the (now disconnected) smooth strict transform
   C̃, and the adjunction identity "C^2 + CK_X − Σ m_i(m_i − 1) = 2g − 2" of Proposition 3.5 (p. 415): for a
   disjoint union of smooth curves p_a(C̃) − 1 = Σ(g_i − 1), so both hold exactly with Remark G's g;
   (d) connectedness is never used. So Remark G is justified by the printed proof. **Holds.**
2. **Hypotheses on the surfaces.** Ṽ: smooth projective, general type (Auel-Singer Lemma 1.1). Z: smooth by the
   local computation of Lemma G1-Z (at a node x over the triple point P = (i, m, k), F = ξ1^2·u·h^2 with u an
   even unit and h even, so √F is odd and the normalisation is C{ξ1, ξ2}); K_Z = pullback of K_V is ample, so Z
   is minimal of general type. We re-derived each step of G1-Z: div F even (z_i + √−1 z_k vanishes to order 2
   along R_m^−, z_00^8 contributes 8R_00), the case analysis for the other progressions (two grid lines share
   at most one cell), and z_00 = z_m when the centre is in P. Z': blow-up of a general-type surface, κ = 2.
   **Holds** (status of G1-Z: `written proof, unrefereed`; its two independent AI readings and ours agree).
3. **Invariants.** e(V) = 768 − 256 = 512; Z → V étale in codimension 1 of degree 2: K_Z^2 = 1152,
   e(Z) = 2·512 − 256 = 768; Z': K^2 = 896, c2 = 1024. **Correct.**
4. **Intersection numbers.** (π^*Γ)^2 = 256 d^2, K_V = π^*O(3/2) (Hurwitz: −3 + 9/2), ρ^*π^*Γ = D + Σ (n_x/2) E_x
   gives D^2 = 256d^2 − N2/2; on Z, D_Z = Ψ^*Γ with Ψ of degree 512; on Z', D' = σ^*D_Z − Σ n_x e_x. The
   multiplicity lemma mult_{y_x}(D_Z) = 4m_P: near y_x the plane coordinates are u = z_i^2, v = z_k^2, quartic
   forms in ξ, algebraically independent, so the leading form of h(u(ξ), v(ξ)) has degree 4m_P. **Correct.**
5. **Genus of D_Z.** Each component of the normalisation of D_Z is a double cover of a genus-1 component of D
   (or one of two copies), branched only over branches of D through nodes, at most one point per branch, and the
   number of such branches at x is ≤ D·E_x = n_x. Riemann-Hurwitz: g − 1 = r/2, 0 ≤ r ≤ N1. **Correct.**
6. **Worst case.** ∂M/∂(g − 1) = −3α^2 + 6α = 3α(2 − α) ≥ 0 on [0, 1], so the largest admissible r (= N1) is the
   weakest constraint; the forms decrease in S2, so S2 = S1^2/8 is the weakest. **Direction correct.**
7. **Divided forms (ours, from Theorem 1.3 (i)):**
   F_Ṽ = 27/4 − 3αd + α^2(d^2/2 + 9d/4) − α^2 S2/2;
   F_Z = 9/4 − 3αd + (3/4)α S1 + α^2(d^2/2 + 9d/4 − (3/8)S1);
   F_Z' = 17/4 − 3αd + (1/4)α S1 + α^2(d^2/2 + 9d/4 − S2/2).
   Identical to the note's §4. **Correct.**
8. **The bound.** Our scan (`literature/miyaoka_bound.py`, exact `Fraction` arithmetic, all integer S1 in
   [0, 3d], d ≤ 400, S2 = S1^2/8; 92 s single-threaded) finds the largest surviving d = 152 and
   D(0..12) = 4, 5, 6, 7, 7, 8, 9, 10, 11, 12, 12, 13, 14 — **identical** to the note. We did not re-check the
   note's rational certificate at d0 = 154 for *all* d ≥ 154; our scan covers d ≤ 400, and §5 explains the
   large-d behaviour (for fixed σ = S1/d the minimum over α tends to a limit; the certificate handles all σ).
   Status: `computer algebra / numerics only` for the scan, `written proof, unrefereed` for the certificate.

**Verdict:** no significant issues found. Concerns that remain (not defects): (a) everything rests on
Lemma G1-Z, which no human has refereed — it is the step to have refereed first; (b) the bound d ≤ 152 is
huge for a classification (the note itself says degrees 6 ≤ d ≤ 152 are not classified); (c) only *geometric*
genus 1 is covered; nothing about rational points.

**Theorem 1.1 directly on Z (no Remark G):** with K^2 = 1152, c2 = 768: a = 6 + 3√2 ≈ 10.24,
b = 1728 + 1152√2 ≈ 3357.2. For an irreducible genus-g' curve C' on Z, K_Z·C' ≤ a(g' − 1) + b. Applied to one
component of the lift of C this gives only a weak bound (≈ 3357/1.5 on the plane degree when C misses the nodes),
which is why the note uses the whole orbit D and Remark G.

## 4. Eight-square surface with 96 nodes

Configuration: release one cell on two grid lines (e.g. (i, j) = (1, 0)); 6 triple points kept, 96 nodes;
resolution: K^2 = 128, c2 = 256, e(V8) = 160.
- **The double cover exists** by the same construction: F8 = Π over the 6 kept progressions
  (z_{i_P} + √−1 z_{k_P}) / z_00^6 (the centre is kept; 6 is even, so div F8 = 2(Σ R^− − 3R_00)); the local
  analysis at a node is word for word that of G1-Z. Status: `written proof, unrefereed` (our transfer).
  K_Z^2 = 256, c2(Z) = 2·160 − 96 = 224, 3c2 − K^2 = 416; Z' has K^2 = 160, c2 = 320.
- **What Theorem 1.3 (i) + Remark G gives** (same three forms with N = 128, κ = 1, 16 nodes per triple point,
  N1 = 64 S1, N2 = 256 S2, S1 ≤ 8d/3, S2 ≥ S1^2/6): genus-1 curves whose image misses the kept triple points have
  plane degree d ≤ 13; generally d ≤ D8(S1) with D8(0..12) = 13, 16, 20, 24, 28, 31, 35, 39, 43, 47, 50, 54, 58.
  But for every d tested (100, 400, 1600, 6400) there are surviving S1 with S1/d ≥ 0.23…0.2625 (at d = 6400 the
  survivors are 1680 ≤ S1 ≤ 12147). So **no global degree bound**: curves of genus 1 that pass through the nodes
  with total multiplicity above roughly a quarter of the degree are not controlled.
- Theorem 1.1 on Z8 (K^2 = 256 > c2 = 224): a = (512 + √212992)/32 ≈ 30.4, b ≈ 3279 — a bound for each
  irreducible curve on Z8 in terms of its own genus, which grows with the number of branches through the nodes;
  hence again no uniform bound for genus-1 curves on X_8 that pass through many nodes. Corollary 1.2 does give
  **finiteness of curves of genus ≤ 1 on Z8 itself**, hence of genus-≤1 curves on X_8 whose lift to Z8 still has
  genus ≤ 1 (curves missing the nodes, or meeting them so that the double cover is unramified). Status: our
  deduction, `written proof, unrefereed`.
- The other two eight-square configurations (80, 64 nodes) and every seven-square one: a node-branched double
  cover has K_Z^2 = 2K^2 and c2(Z) = 2(c2 − ℓ) − ℓ = 2c2 − 3ℓ, so K_Z^2 > c2(Z) iff ℓ > (2/3)(c2 − K^2):
  for X_8 iff ℓ > 85.3 (only the 96-node surface), for X_7 iff ℓ > 42.7 (none; maximum 40). With 5 or 3 kept
  triple points the analogue of F has an odd number of factors, and the construction above does not even give
  an even divisor.

## 5. Why nothing for the seven-square surfaces

For curves missing the nodes (S1 = 0) the Z-form is
M(α) = α^2 N(d^2 + 3κd) − 4ακNd + (3c2(Z) − K_Z^2) with N = 2^(k−1) the degree of X_k → P^2 and
K = π^*O(κ), κ = (k − 6)/2. Taking α = c/d and letting d → ∞, min_c of the limit is
(3c2(Z) − K_Z^2) − 4Nκ^2 = (3c2(Z) − K_Z^2) − 2K_Z^2 = 3(c2(Z) − K_Z^2), because K_Z^2 = 2Nκ^2. So the method
bounds large degrees exactly when **K_Z^2 > c2(Z)**, the Bogomolov condition, even though Theorem 1.1 is not
used. For X_7 with 40 nodes, K_Z^2 = 32 < c2(Z) = 40 (and on the resolution itself 16 < 80): the forms stay
non-negative for every d, and our scan confirms survivors for all d ≤ 400 and every S1. Remark C of Miyaoka
("It is yet to be seen whether the assumption is really necessary or redundant") applies: no published tool
removes it.

## Reproduction

`python3 -I literature/miyaoka_bound.py` (standard library; about 90 s). Prints, for X_9, X_8 (96 nodes) and
X_7 (40 nodes), the largest surviving plane degree up to 400 and D(S1) for S1 = 0..12.
