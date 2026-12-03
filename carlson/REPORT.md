# Carlson's rational-curve theorem: line-by-line verification (Stage I, track `carlson`)

Subject: D. Carlson, "Rational curves on the surface of 3×3 magic squares of squares", aiXiv:2612.00004v1,
submitted 1 December 2026 (paper dated 30 November 2026), 22 pp., <https://aixiv.online/abs/2612.00004>.
aiXiv labels it "AI-derived"; its process notes say "Not fully lean-checked; verification is in progress";
it is not peer reviewed. Numbering below is the paper's.

## 1. Outcome

- **No error found. The proof of Theorem 1.1 is complete as written**, up to routine details a referee
  would accept (listed in §6; none needs a new idea). Every step was either checked by hand here or
  recomputed with independent exact code; every hand formula printed in the paper was checked against
  formula (2); the 23 script hashes of Appendix A match the cited commit.
- The step where "all" is claimed (Proposition 5.5, the rational integral curves of the web) is sound: the
  first-integral identity (Lemma 5.3) turns the web into the dual of the pencil of cubics
  `c1(c1² − c0²) = λ c2(c2² − c0²)`, whose only singular members are λ ∈ {0, ±1, ∞} (recomputed by
  elimination); so a non-linear integral curve is either the dual of a smooth cubic (genus 1) or one of the
  two conics Γ±. The argument uses only `F = 0` along the curve, so envelopes and singular solutions are
  covered. Details in §4.
- The genus of each lift of Γ± is **5** (32 components each), recomputed from the parity data and
  cross-checked by Kani–Rosen.
- Remark 4.4 (the regular part of the trivial-character space `H₄`, dim 6, is spanned by ω₄) is
  **reproduced independently** (dimension bounds modulo a prime plus the explicit ω₄, so exact). Remark 9.2
  (no second regular differential for m ≤ 9, all 256 characters) is in the paper, is not used by the proof,
  and was **not rechecked** beyond the trivial character for m ≤ 4.
- Citations of Bruin–Thomas–Várilly-Alvarado and Auel–Singer are accurate (§7). Carlson's repository
  formalises in Lean some identities and finite data of the proof, none of its geometry; the paper itself
  claims no Lean check (§8).
- Short notes (§10): no curve of genus 1 on the resolution is an integral curve of the web, so ω₄ has no
  zero on any genus-1 curve, which forces strong local conditions (unrefereed sketch). ω₄ does not descend to
  any seven- or eight-square surface, none of them carries a trivial-character symmetric m-differential for
  m ≤ 4, and the web's 17 rational leaves give 67 (configuration, leaf) pairs with lifts of genus ≤ 1 there,
  none of them carrying a non-degenerate rational point.

Status labels for the main items: Theorem 1.1 and Corollary 1.2: **written proof, independently refereed**
(this report, one AI referee; no person has read it; a second, slower referee is advisable for a headline
classification). All recomputations: **computer algebra / numerics only** (exact arithmetic). §10:
**written argument, unrefereed** and **computer algebra only**, as marked there.

## 2. Setting and coordinates

Carlson's Lucas form `E+α, E−α−β, E+β / E−α+β, E, E+α−β / E−β, E+α+β, E−α` is this repository's layout with
**(E : α : β) = (m : S : D)**. Cell (i, j) has value `ℓ_c = m + iS + jD`. Carlson calls (±1,0), (0,±1)
"corner cells" (corners of the displayed square: m ± S, m ± D) and (±1,±1) "edge cells" (m ± S ± D).
V ⊂ P⁸ is cut out by the six quadrics expressing that (z_c²) is magic; π: V → P² is the quotient by
G = {±1}⁹/±1 ≅ (Z/2)⁸, branched along the nine cell lines; Ṽ is the blow-up of the 256 nodes.

## 3. The theorem and the lemmas it rests on

**Theorem 1.1.** k algebraically closed, char 0. The irreducible curves of geometric genus 0 on Ṽ are
exactly the 256 exceptional curves E_q and the strict transforms of the 128 conics over S = 0 and D = 0
(64 each; their points are the squares with entries among m − D, m, m + D, resp. m − S, m, m + S).
Equivalently the genus-0 curves on V are these 128 conics; V has no rational curve of degree ≠ 2.

**Corollary 1.2.** (1) K a field of char 0, z_c ∈ K(s) not all 0, g ≠ 0 with (g z_c²) magic: the family is
constant up to a common factor, or S ≡ 0, or D ≡ 0 (at most three distinct entries). (2) V contains no
line and exactly 128 irreducible conics.

Dependencies (hypotheses as in the paper):

| # | Statement | Hypotheses |
|---|---|---|
| L2.1 | The nine cell lines meet in 8 triple points (one per collinear triple {P, M, Q} of the index grid, ℓ_M = (ℓ_P + ℓ_Q)/2) and 12 double points; per line (triple, double) = (2,4) corner, (3,2) edge, (4,0) centre | — |
| L2.2 | (1) the six quadrics define a reduced, irreducible, normal complete intersection of degree 64; (2) π étale off the lines, smooth with `π(w,s) = (w², s)` over a single line, smooth over a double point; (3) over each triple point 32 points, each formally `y_M² = (y_P² + y_Q²)/2` (an A1 node): 256 nodes | char ≠ 2, k alg. closed |
| L2.3 | π⁻¹(S = 0) is the union of 64 smooth conics `z_{i,j} = ε_{i,j} y_j`, `y₋₁² + y₁² = 2y₀²`; same over D = 0; each passes through 6 nodes | — |
| L3.1 | ω ∈ H⁰(X, SᵐΩ), X smooth projective surface, m ≥ 1: ν*ω = 0 on the normalisation of every genus-0 curve | — |
| L3.2 | π*η regular at the generic point of a component over L_c iff ord_L(c_k) ≥ −⌊k/2⌋ in the basis (df)^k(ds)^(m−k) | f local equation of L_c, s with s|_L non-constant |
| L3.3 | if every monomial of the ξ-expansion of ϖ*ω has degree ≥ m (ν ≥ m), then ρ*ω is regular along E_q (one direction only; Remark 3.4 shows the converse fails) | ω regular on a punctured neighbourhood of q |
| L3.5 | ν = 4o + 3m − 4e, o the order of the numerator at the triple point, e = e_P + e_M + e_Q | η = N / ∏(ℓ_c/L0)^{e_c}, N regular at x; ω regular on a punctured neighbourhood of q |
| P4.2 | ω₄ = (π∘ρ)*η₄ is a non-zero section of S⁴Ω_Ṽ, η₄ = Ñ(x; x×dx)/(m² ∏_{c≠0} ℓ_c) | — |
| P5.1 | for C ⊂ Ṽ irreducible of genus 0, not exceptional, Γ = π(ρ(C)) is a cell line or an integral curve of the web Ñ(x; T_xΓ) = 0 | char 0 |
| L5.2 | exactly 15 integral lines: 9 cell lines, S = 0, D = 0, S ± D = ±√3 m | — |
| L5.3 | κ = p(p² − u²)/(u² − 1) satisfies ∂κ/∂p + a ∂κ/∂u = −F/(u² − 1)² | identity |
| L5.4 | K_λ smooth for λ ∉ {0, ±1, ∞}; K₀, K_∞ three concurrent lines; K_{±1} = line ∪ smooth conic | — |
| P5.5 | a non-linear integral curve has geometric genus 1, or is Γ₊: 4(S² − SD + D²) = 3m², or Γ₋: 4(S² + SD + D²) = 3m² | char 0 (biduality, Gauss map) |
| L6.1 | over a rational Γ (not a cell line), 2^(8−r) components, each a (Z/2)^r-cover of P¹ branched at b points, genus 1 + 2^(r−2)(b − 4); cell lines: 2^(7−r) components | char 0 (tame) |
| P6.2 | Table 1: genus 0 only over S = 0, D = 0 | — |

## 4. Verdicts, step by step

Scripts are in this folder; "recomputed" means independent code written for this review (exact, sympy over
Q or Q(√3), or ranks modulo primes where stated).

| Step | Paper's claim | Verdict | Evidence |
|---|---|---|---|
| L2.1 | 20 points: 8 triple at (0:1:0), (0:0:1), (0:1:±1), (1:±1:0), (1:0:±1); 12 double; per-line counts | **recomputed** | `v1_surface.py` |
| L2.2 (singularities) | 256 nodes and nothing worse | **recomputed + verified by hand**: Jacobian rank of the six quadrics is 6 at every point except those over triple points (rank 5); there the residual quadric is `μ_P z_P² + μ_M z_M² + μ_Q z_Q²` with all μ ≠ 0 (an A1 point); 8 × 2⁶/2 = 256. The local power-series argument of the paper is correct | `v1_surface.py` |
| L2.2 (reduced, normal, irreducible) | CI of degree 64, Serre's criterion, generic fibre a field of degree 2⁸ | **verified by hand** (the eight affine forms 1 + ia + jb are distinct linear polynomials, so no product of a non-empty subset is a square) | — |
| L2.3 | the 128 conics, 6 nodes each | **recomputed** (all 128 parametrised via Bremner's `y₀ = u² + v², y∓1 = u² ∓ 2uv − v²` lie on V and are distinct) | `v1_surface.py` |
| L3.1 | vanishing on rational curves | **verified by hand** (S^mΩ_{P¹} = O(−2m)) | — |
| L3.2 | criterion along ramification curves | **verified by hand** (both directions; independence of f, s) | — |
| L3.3 | ν ≥ m ⇒ regular along E_q | **verified by hand** (chart ξ₁ = ζ, ξ₂ = ζh, Z = ζ²; exponent ν′ + 2l − m ≥ 0 and even). Remark 3.4's counterexample to the converse also checked by hand; this is the correction recorded in the repository's erratum to the research notes, and the paper uses only the true direction | — |
| L3.5 | ν = 4o + 3m − 4e | **verified by hand** (Jacobian of Φ = 32 y_P y_Q y_M ≠ 0, leading forms, `in(Hg) = H in(g)`) | — |
| (1) = (2) | affine and homogeneous η₄ agree; order-8 symmetry | **recomputed** | `v2_differential.py` (1) |
| 4.1(1) | Lemma 3.2 along the nine cell lines; printed orders [2,1,0,1,0], centre [2,1,2,1,0] | **recomputed** in two charts per line (orders identical to the paper's in its chart); every printed hand formula (corner, edge, centre) checked | `v2_differential.py` (2), `v2b_printed_formulas.py` |
| 4.1(2) | o = 1 off m = 0, o = 2 on m = 0, e = 3 resp. 4, ν = 4 at all eight triple points | **recomputed three independent ways at all eight triple points** (not by symmetry): (a) Lemma 3.5's o and e; (b) the blow-up chart (R1) with L0 = ℓ_{c0} (c0 a cell not through the point, so t = z_P/z_{c0} and s = z_Q/z_P are rational functions and honest coordinates at the generic point of E_q): t-orders [0,1,2,3,4], not identically 0 on E_q; (c) the double cover (R2): every coefficient has ξ-order exactly 4. Route (b) alone proves regularity along E_q without Lemmas 3.3/3.5. The printed degree-o parts and Appendix B's five coefficients agree | `v2_differential.py` (3), (4); `v2b_printed_formulas.py` |
| P4.2 | ω₄ regular on Ṽ, ω₄ ≠ 0 | **verified** (Hartogs on the smooth Ṽ; three cases of prime divisors) | — |
| R4.3 | on the 16 genus-1 curves over m = 0, ω₄|_R = dγ⁴/(γ²(γ²−1)²) ≠ 0 | **recomputed** | `v2b_printed_formulas.py` |
| R4.4 | dim H₄ = 6; its regular part is ⟨ω₄⟩ | **recomputed independently** (not used by the proof): in the 440-dimensional space of trivial-character candidates, dimension ≤ 6 after the line conditions (the paper's 6) and ≤ 1 after the exact node conditions (ranks mod 2147483629 give upper bounds); ω₄ satisfies all conditions, so the regular part is exactly ⟨ω₄⟩ | `v6_trivial_character.py`, `v6_trivial_character.txt` |
| P5.1 | genus-0 curves map to cell lines or integral curves | **verified by hand** | — |
| (3) | F(a,p,u) = Q(a, ap−u; 1, p) = 2apu(p²−1) + (u²−1)(u²−3p²) | **recomputed** | `v3_web.py` |
| L5.2 | exactly 15 integral lines | **recomputed** (11 solutions (p₀,u₀), vertical lines a₀ ∈ {0, ±1}, line at infinity) | `v3_web.py` |
| L5.3 | first-integral identity | **recomputed**; equivalently: the four web directions at x are the critical points of κ on the pencil of lines through x (this is why it is a 4-web) | `v3_web.py` |
| L5.4 | singular members λ ∈ {0, ±1, ∞}; factorisations | **recomputed** (lex Gröbner elimination gives λ² − 1 in the chart c₀ = 1; λ = 0, ∞ are three lines concurrent at infinity; no singular point at infinity for λ ≠ 0); Euler-number check 4 + 4 + 2 + 2 = 12 verified by hand | `v3_web.py` |
| P5.5 | non-linear integral curves: genus 1 or Γ± | **verified by hand; Γ± recomputed** (dual conics, explicit rational parametrisations, Q(γ; γ′) ≡ 0, κ ≡ ±1). Converse direction spot-checked: the dual of the smooth cubic K₂ is an integral curve | `v3_web.py` |
| R5.6 | discriminant −432a²b²·D·T; η₄ vanishes as a tensor only at (1:±1:0), (1:0:±1) | **recomputed** (not used; "absolutely irreducible" for T not checked) | `v2b_printed_formulas.py` |
| L6.1 | Kummer components and genus formula | **verified by hand** | — |
| P6.2 / Table 1 | b, r, genus, components for S = 0, D = 0, the four √3-lines, Γ±, nine cell lines; every parity support of Table 1 | **recomputed** (factorisation of the pulled-back cell forms over Q or Q(√3)); genus cross-checked by Kani–Rosen (sum over the 2^r − 1 quadratic subcovers). Γ±: tangent to the six lines of cells (±1,0), (0,±1), (1,−1), (−1,1) [for Γ₊], crossing (1,1), (−1,−1), (0,0) twice each: b = 6, r = 3, **genus 5**, 32 components | `v4_genera.py`, `v4_genera.txt` |
| Thm 1.1, Cor 1.2 | assembly | **verified by hand** | — |
| R9.2 | no regular tensor other than ω₄ (m = 4), ω₄² (m = 8) for 2 ≤ m ≤ 9, all 256 characters | **not checked** beyond the trivial character, m = 2, 3, 4 (dimensions 0, 0, 1). The paper says it is computed modulo a prime by one program and not used; it is not used | `v6_trivial_character.py` |
| App. A | script hashes at commit e3c8fb6 | **recomputed**: all 23 SHA-256 prefixes match | (read-only clone of the cited repository) |
| §8, App. A.3 | Magma runs; F_p/Q searches | **not checked** (no Magma here; the searches are tests, not proof) | — |

### The "all" step, examined hardest (Proposition 5.5)

Let Γ be an integral curve that is not a line. In the chart m = 1 with a = S/m separating, p = b′,
u = ap − b: F(a,p,u) = 0 and u′ = ap′ hold in k(Γ); p′ ≠ 0 since Γ is not a line; u² ≢ 1 (else ap′ = 0).
By Lemma 5.3, κ′ = p′(κ_p + aκ_u) = −p′F/(u² − 1)² = 0, so κ ∈ k(Γ) has zero derivative, hence is a
constant λ (char 0, k algebraically closed). Thus every tangent line (u : −p : 1) of Γ lies on K_λ, and the
dual curve Γ^∨ (the closure of the Gauss image, irreducible, not a point since Γ is not a line) is a
component of K_λ; it is not a line, else Γ = (Γ^∨)^∨ would be a point. By Lemma 5.4 either K_λ is a smooth
cubic and the Gauss map Γ ⇢ Γ^∨ is birational (reflexivity in char 0), so g(Γ) = 1; or λ = ±1 and Γ^∨ is
the conic, Γ = Γ±. Each link was checked: the identity (exact), the singular members (elimination, both
charts, plus the Euler-number check), the duals of the two conics (exact), and the fact that the argument
never uses a choice among the four web directions at a point (it uses F = 0 only), so curves inside the
discriminant locus and envelopes are included. The base points of the pencil are the nine cell lines, which
are integral lines and are handled by Lemma 5.2. I found no gap here.

## 5. Machine-readable objects

`data.json` (written by `make_data.py`, which re-asserts every identity it writes), in coordinates (m:S:D):
the numerator Ñ(x; w) and denominator of η₄, the affine form Q, pole orders; the web F(a,p,u), the first
integral κ and the pencil K_λ with its singular members; the fifteen lines as coefficient vectors
[c₀, c₁, c₂] of c₀m + c₁S + c₂D = 0 (entries such as `sqrt(3)` are sympy strings); the two conics with
rational parametrisations, κ-values, tangency data and lift invariants; the eight triple points with (e, o, ν)
and the (R1) t-orders; Table 1 with all parity supports.

## 6. Is the proof complete? What should be added

Complete as written. Points a careful referee would ask to be stated (none changes a result):

1. **Formal versus algebraic coordinates at the nodes.** Lemmas 3.3 and 3.5 work in completed local rings
   (Hensel square roots y_c with a coordinate L0). That regularity at the generic point of E_q can be read
   there is standard (blow-up commutes with completion), but it is not said. Simplest fix: take L0 = ℓ_{c0}
   for a cell c0 not through the triple point; then y_c = z_c/z_{c0} are rational functions on V, the
   maximal ideal of the node is (y_P, y_Q, y_M), and the chart (R1) gives honest coordinates (t, s) at the
   generic point of E_q. With this choice the (R1) computation (the paper's "cross-check", recomputed here at
   all eight triple points) is itself a complete proof of regularity along the exceptional curves.
2. **Lemma 6.1, components.** The identification of the factors of the Kummer algebra over k(Γ) with the
   irreducible components of π⁻¹(Γ) (and of their normalisations with the Kummer covers of P¹) deserves one
   sentence: Γ is not in the branch locus, so the generic fibre of π over Γ is étale.
3. **Corollary 1.2(1) wording.** "z_c² = E + jβ" is meant after dividing by g; with g kept, z_c² is a magic
   square times 1/g. Cosmetic.
4. **Remark 9.2** should say in the statement, not only in the text, that it was computed modulo a prime by
   one program and that a non-zero count is only an upper bound; as printed it reads like a theorem. Not used.

## 7. Bruin–Thomas–Várilly-Alvarado and Auel–Singer: consistency and use

- **BTVA** (Algebra Number Theory 16 (2022) 1377–1405; arXiv:1912.08908v3). Thm 1.5: X_ms (the same
  surface: their seven linear relations among x_i² define the same 3-dimensional space of magic squares) is
  algebraically quasi-hyperbolic, from 256 A1 points > ℓ_min(8) = 217; for m ≥ 47 there are global sections,
  h⁰(S⁴⁷Ω) ≥ 8448; §7: "Xms is out of range of current computational techniques", so Cor. 6.5 cannot be
  applied. Carlson quotes all of this correctly (§1.3) and uses BTVA only as context (Lemma 7.2 for the
  cuboid and §8.1 for Barth's sextic are cited correctly as precedents). Consistency: BTVA predict finitely
  many genus-0/1 curves; Carlson lists 256 + 128 of genus 0. No conflict.
- **Auel–Singer** (arXiv:2609.09351v1). Theorem 2: h^{1,0} = 0, p_g = 111, c₁² = 576, c₂ = 768 (quoted
  correctly); Prop. 3.1: Z3 = 128 conics (genus 0), Z5 = 32 curves of genus 5, Z7 = 16 curves of genus 49;
  Prop. 3.3: 16 smooth genus-1 curves over m = 0, each y² = x³ − x; Prop. 3.6: 16 / 32 / 16 curves of genus
  1 / 5 / 17 over the centre / edge / corner cell lines; Prop. A.1: no lines (Gröbner bases over the 36
  Schubert cells); Remark A.2 leaves open whether the 128 conics are all. Carlson's uses are correct, and his
  Table 1 agrees with AS on every overlapping row; I also recomputed the non-leaf rows S = ±D (2 × 16 curves
  of genus 5 = AS Z5) and S = ±2D, D = ±2S (4 × 4 curves of genus 49 = AS Z7) (`v4_genera.py`, "extra").

## 8. Carlson's repository versus the paper

The paper cites github.com/drew2apps/magic-square-of-squares-lean at commit e3c8fb6 (release 0.8.0); the
aiXiv record says "No repository linked". Read-only inspection (tags to v0.8.3, 2 December 2026):

- At e3c8fb6 the round-16 directory holds the Python/PARI/Magma scripts of Appendix A (hashes match) and the
  Magma request/response log; the Magma runs went through a public online calculator and cannot be re-run
  without Magma. The research notes there carry an erratum (the false "only if" of the node criterion); the
  paper already incorporates the correction (Remark 3.4, Lemma 3.3 one direction only).
- **Lean.** The paper claims no Lean check. Lean material appeared after the paper: release 0.8.2
  (1 December; 127 theorems, modules `M3Identities`, `M3Finite`, `M3Rank`) and 0.8.3 (2 December; 155
  theorems, `M3K14*`), on Lean 4.36 / Mathlib. By the repository's own description they check identities and
  finite data: formula identities, the solutions of Lemma 5.2, the smoothness statements of Lemma 5.4, the
  dual conics Γ±, Lemma 2.1, Table 1 row by row (supports, b, r, genus and component formulas), Lucas' form,
  the six quadrics at the level of points, the eight forms prime and pairwise non-associated, the w-order
  identities on each cell line, the (R1) t-orders and Appendix B's coefficients, and the algebra of the
  derivation step of Proposition 5.5. Not formalised (also by its own description): the charts and
  valuations, Lemma 3.2, Lemma 3.5, the field theory of Proposition 5.5 and its "genus 1", Kummer theory,
  Riemann–Hurwitz, and the deductions. The repository keeps the theorem at its tier C ("written proof with
  exact computations, not in Lean"); its reviews were by AI agents, "no person has read it".
- The repository also contains genus-1 material beyond the paper (statements M3-14 to M3-17 in the research
  notes; `experiments/genus1_bound/`; regular symmetric differentials of degree 20 and 24 from round 17,
  computed modulo primes). These are outside this task (the nine-genus1 track checks them); see §10.

## 9. Cross-check with the owner's earlier heights attack

`prior/heights/REPORT.md` items C1–C12 overlap Carlson's list; there is **no disagreement**:
C1 (Kummer genus formula) is Lemma 6.1; C2 (lines: only S = 0, D = 0 lift to genus ≤ 1 away from the zero
loci; m = 0 gives 16 genus-1 curves; edge-cell lines genus 5, corner-cell lines genus 17) matches Table 1
(the digest's phrase "corner-zero lines m±S±D = 0" uses a different corner convention; the genera agree
with the cells); C3 (no conic lifts to genus ≤ 1) is consistent with Γ± lifting to genus 5; C8 (the 128 conics
are all conics) is Corollary 1.2(2); C10–C12 (no rational curve with plane image of degree ≤ 5; rational
quartics, quintics, septics lift to genus ≥ 2) are implied by Theorem 1.1. Carlson's theorem, if accepted,
supersedes C8, C10–C12 for genus 0; for genus 1 the heights items remain the only degree-bounded results.

## 10. Short notes

### 10.1 Genus 1: what the paper leaves open

Remark 9.1 leaves genus 1 open: on a genus-1 curve ω₄|_C is a constant times (dz)⁴, and the paper does not
say whether that constant can vanish or what it implies. Two observations (my derivation; the repository's
research notes claim the first as M3-14 and something like the second as M3-15, both unreviewed there):

1. *No curve of geometric genus 1 on Ṽ is an integral curve, so ω₄ has no zero on its normalisation*
   (**written argument, unrefereed**). If ω₄|_C ≡ 0 the image Γ is a cell line or an integral curve
   (Prop. 5.1's argument). Over the cell lines the genus-1 curves are the 16 over m = 0, where ω₄|_R ≠ 0
   (Remark 4.3, recomputed). The integral lines and Γ± lift to genus 0, 49, 17, 5. The remaining integral
   curves are the duals Γ_λ of smooth cubics K_λ (genus 1). For a base point c of the pencil there are at
   least three points Q ≠ c of K_λ whose tangent passes through c (solutions of 2Q = −c in the group law
   with a flex as origin; Q = c only if c is a flex); none is a flex (3Q = 0 and 2Q + c = 0 give Q = c),
   and a cubic has no bitangent, so the dual point of T_Q K_λ is a smooth point of Γ_λ where L_c crosses
   transversally (T Γ_λ there is Q^∨ ≠ c^∨). That point is a branch point, b ≥ 1, and every component over
   Γ_λ has genus 1 + b·2^(r−2) > 1 (generically b = 36, r = 8: genus 2305, the figure in the repository).
2. *Consequence:* writing ψ: C̃ → Γ̃ for the (Z/2)^r-cover, ord_P(ν*ω₄) = e_P·ord(η₄|_Γ̃) + 4(e_P − 1) = 0 at
   every place, so **η₄ restricted to the normalisation Γ̃ has order 0 at every unbranched place and order
   exactly −2 at every branch place.** Since η₄ has only a simple pole along every one of the nine cell
   lines, the plane image of a genus-1 curve cannot cross any cell line transversally at a point on no
   other cell line, and off the cell lines it is nowhere tangent to the web and has no cusps. This is a
   finite, checkable local condition, a natural first filter for Stage IV (**written argument,
   unrefereed**). It concerns curves whose plane image crosses a cell line; the 16 genus-1 curves over
   m = 0 map into the centre line and are not affected. *Correction (after the second referee):* an earlier
   version restricted this to the eight non-central lines, taking the factor m² in the denominator of
   formula (2) for a double pole. In fact Ñ(x; x × dx) is divisible by m (on the incidence x·c = 0,
   Ñ(x; c) = (m/3)·x·(∇A(c) × ∇B(c)) with A = c₁(c₁² − c₀²), B = c₂(c₂² − c₀²); rechecked exactly), so the
   pole along m = 0 is simple as well, with residual coefficient 2γ(1 − γ²) dE³ dγ in the chart S = 1.

### 10.2 The seven- and eight-square surfaces

- **ω₄ itself does not descend.** On X_A (A the square cells) π is unramified over a released line, so the
  simple pole of η₄ there (simple on m = 0 too; see the correction in 10.1) survives: ω₄ is not regular on any seven- or eight-square
  surface (by Lemma 3.2 with no ramification). The vanishing argument therefore gives nothing directly.
- **No trivial-character symmetric differentials in low degree** (**computer algebra only**, ranks modulo
  a prime, so the zero dimensions are exact): for every one of the 8 seven-square and 3 eight-square
  configurations, the trivial-character part of H⁰(X̃_A, S^mΩ) is 0 for m = 2, 3, 4 (for m = 4 a few
  tensors satisfy the line conditions, but the exact node conditions kill them). Other characters were not
  scanned. Node counts by configuration: X₈ 80 / 96 / 64 (released edge / corner / centre), X₇ 16–40,
  agreeing with the literature track's counts (`v6_trivial_character.txt`).
- **The web's rational leaves on X₇, X₈** (**computer algebra only**, `v7_lifts_7_8.py`): lifting the 15
  lines and Γ± to the 11 configurations gives 67 (configuration, curve) pairs of genus ≤ 1. None carries a
  non-degenerate rational point: over S = 0 and D = 0 the boards have at most three distinct entries; over a
  cell line one entry is 0; over Γ± (genus 0 when the released cells are {(0,0), (1,1)} for Γ₊ or
  {(−1,1), (1,−1)} for Γ₋, genus 1 in 10 other (orbit representative, conic) pairs) every component needs
  √3, i.e. is defined only over Q(√3), so its rational points lie where a cell form vanishes. This is the
  systematic form of the starting observation 3(m² − S²) = (S − 2D)² on Γ₊; the √3-lines have only one
  rational point. (Over cell lines the components need √2 or √−1 as well, but carry a zero entry anyway.)

## 11. Statements for Lean

All are finite or identities; `CarlsonStatements.lean.draft` (generated by `make_lean.py`; **not compiled** by this
track) gives exact Lean 4 / Mathlib statements with intended proofs (`ring`, `decide`, `norm_num`):

- L1 (Lemma 2.1): exactly 8 triples of distinct cells with det(1, i, j) = 0; no four concurrent.
- L2 (Lemma 2.3): (u² − 2uv − v²)² + (u² + 2uv − v²)² = 2(u² + v²)².
- L3: Ñ((1, a, b); (1, a, b) × (0, da, db)) = Q(a, b; da, db) (formula (1) = (2)).
- L4: Ñ invariant under S ↦ −S, S ↔ D (with the induced action on w).
- L5 (Computation 4.1(1)): the explicit quartic expansion of Ñ(x; x × dx) on the corner line, edge line
  (chart D = 1) and centre line (chart S = 1), whose coefficients carry the divisibility Lemma 3.2 needs.
- L6 (Computation 4.1(2)): at (1:1:0), (0:0:1), (0:1:1), Ñ = (printed degree-o form, o = 1, 2, 2) + Σ
  (monomials of degree o + 1)·(explicit polynomials).
- L7 (identity (3) and Lemma 5.3, cleared): Q(a, ap − u; 1, p) = F and (3p² − u²)(u² − 1) − 2aup(p² − 1) = −F.
- L8 (Lemma 5.2): pu(p² − 1) = 0 ∧ (u² − 1)(u² − 3p²) = 0 ⇔ (p, u) in the eleven-element list (field of
  char 0 with r² = 3). Proof left as `sorry` (case analysis).
- L9 (Lemma 5.4): singular point with λ ≠ 0 ⇒ λ² = 1 (`sorry`, a `linear_combination`); the two
  factorisations (`ring`).
- L10 (Γ₊): the parametrisation (2(t² − t + 1), 2t² − 2t − 1, t² − 4t + 1) lies on Γ₊ and Ñ(γ; γ × γ′) = 0.
- L11 (Table 1): the genus and component arithmetic; the parity supports and F₂-ranks are finite data in
  `data.json` that need factorisation identities (`ring`) plus an F₂-rank (`decide`).
- Further candidates (not written): the (R1) t-order statements at all eight triple points (rational-function
  identities after clearing the explicit denominator), and the 128-conic list. Carlson's repository already
  has kernel-checked versions of many of these (Lean 4.36); porting them to this repository's toolchain is
  an alternative.

## 12. Reproduction

Python 3 with sympy 1.14 (the repository's `.venv`), plus numpy and python-flint 0.9 for
`v6_trivial_character.py` and `make_data.py` (a separate environment with these three packages works for
all scripts). Run from this folder, single-threaded:

| Command | Checks | Time |
|---|---|---|
| `python3 -B v1_surface.py` | Lemmas 2.1–2.3 | 2 s |
| `python3 -B v2_differential.py` | (1) = (2), symmetry, 4.1(1) all nine lines, 4.1(2) at all eight triple points three ways, Appendix B | 9 min |
| `python3 -B v2b_printed_formulas.py` | every hand formula of Computation 4.1, Remarks 4.3, 5.6 | 5 s |
| `python3 -B v3_web.py` | (3), Lemmas 5.2–5.4, Γ± | 9 s |
| `python3 -B v4_genera.py` | Table 1 with Kani–Rosen, AS rows | 2 s |
| `python3 -B v6_trivial_character.py 2 3 4` | Remark 4.4; X₇, X₈ trivial character (mod p) | 1 min (m ≤ 4) |
| `python3 -B v7_lifts_7_8.py` | leaves on X₇, X₈ | 1 min |
| `python3 -B make_data.py`, `python3 -B make_lean.py` | `data.json`, `CarlsonStatements.lean.draft` | 10 s |

Outputs are committed beside the scripts (`*.txt`). No randomness; the mod-p ranks use p = 2147483629 and
41 sample values of the chart parameter (more than the degree of every condition in it).

## 13. Next (ordered by expected value)

1. **Genus 1 on the nine-square surface (Stage IV):** turn §10.1(2) into a finite filter (places of the
   plane image where η₄ must have order exactly 0 or −2) and combine it with the degree bounds of the heights
   attack (C13) and of Carlson's repository (G1-B), to be refereed by the nine-genus1 track.
2. **Second referee** for Theorem 1.1 (a different model family), focusing on §6 items 1–2 and on Lemma 3.5.
3. **Lean:** compile `CarlsonStatements.lean.draft` in the project; fill L8, L9; add the (R1) node identities and
   Table 1's factorisations.
4. **All characters on X₇, X₈ for m ≤ 6** (the scan of `v6_trivial_character.py` extended by the
   factor f_T and the pole bounds ⌊(m+1)/2⌋ on the lines of T): a positive answer would give the seven-square
   surfaces their first explicit symmetric differential; estimated well under 30 minutes per m.
5. Recheck Remark 9.2 for all 256 characters up to m = 6 with the same machinery (not needed for the theorem).
