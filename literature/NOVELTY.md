# Novelty audit of the project's results

Purpose: for each result the project would like to call new, record what the literature and the public
working records already contain. This judges **priority, not correctness** (referees judge correctness).
Searched 2026-12-03. Verdicts: **found** (citation and exact statement; what is ours beyond it),
**partially known**, **not found after these searches**.

Where we looked, for every item (in addition to the item-specific searches below):
- arXiv: the abstract page of Auel-Singer 2609.09351 (versions); web searches on the topic of each item;
  the papers named per item.
- aiXiv (https://aixiv.online): API searches `q=magic square`, `magic squares of squares`, `hourglass`,
  `Campedelli`, `Picard number magic`. Hits on the topic: 2612.00004 (Carlson) and 2610.00154 (O. Babanskyy,
  *Near-miss constructions, interaction surfaces, and prime-support obstructions for the 3x3 magic square of
  squares*, 3 Oct 2026, AI-assisted; read in full, and its four listed results re-run by an independent reviewer of
  this project on 5 Dec 2026).
- Public repositories, read-only shallow clones at their current heads: drew2apps/magic-square-of-squares-lean
  (d477b59, release 0.8.4, 2026-12-03), Kepler71/magic-square-of-squares (d18639c, 2026-09-26),
  BenSinger2005/A-Geometric-Approach-to-3-x-3-Magic-Squares-of-Squares (558c999, 2026-08-16; and its issue
  tracker), uwe-schwarz/magic-squares-of-squares (d35c18f, 2026-08-27); keyword greps over all Markdown, TeX and
  text files (`Picard`, `518`, `426`, `Néron`, `Campedelli`, `product-quotient`, `hourglass`, `ω₃`/`omega_3`,
  `half-space`, twisted differentials, `seven square`).
- The MagicNumbers archive (213 documents, snapshot 2026-10-04): keyword search of `research-data.json`.
- Classical sources already in `BIBLIOGRAPHY.md`.

## Summary table

| # | Result | Verdict | Prior sources | What remains ours |
|---|---|---|---|---|
| 1a | ρ = 426 for the resolution of the nine-square surface | **not found** (exact value); the failure of the published lower bound is **partially known** | Auel-Singer v1, Thm 3 (518 ≤ ρ ≤ 544; no v2, no erratum); GitHub issue #1 on Singer's repository (JorisT78, 2026-10-01): the posted intersection matrix has signature (63, 455, 686), impossible by Hodge index | The exact value 426 and its proof; the eigen-decomposition upper bound; locating the error in pairs of curves through a common node and the corrected rank 424 (the issue locates the problem in the del Pezzo line preimages and stops at "the matrix is invalid") |
| 1b | ρ = 164, 157, 150 for the eight-square surfaces; ρ = 60, 57, 61, 56, 56, 58, 54, 54 for the seven-square ones | **not found** | — (no source computes Picard numbers of seven- or eight-square surfaces; Kepler71 decomposes H^{2,0}(X_9) into 84 K3 and 9 Horikawa pieces, without ranks) | All of it |
| 1c | Picard numbers of the sixteen six-line K3 pieces (20 × 6, 19 × 7, 18 × 3) | **found** | Auel-Singer v1, Table 2 / Remark 4.9 (ρ of the sixteen magic octic K3 surfaces; also computed by Testa and Várilly-Alvarado in 2014, unpublished, per Auel-Singer) | An independent proof, and the identification of the six-line double planes with those K3 surfaces (same transcendental Hodge structure) |
| 2 | The hourglass seven-square surface is a product-quotient (H1 × H2)/(C4 × C2²), H_i of genus 9 over the two j = 0 curves | **not found** for this surface; the phenomenon is **partially known** for the cuboid surface | Beauville, *A tale of two surfaces* (2013/2017), Prop. 1; Stoll-Testa §4 (cuboid surface ≅ (X(8) × X(8))/(Z/2)^3 over Q(i)); Bauer-Catanese-Grunewald-Pignatelli 2012, §6.7 (a product-quotient numerical Campedelli surface with π1 = (Z/2)^3) | The structure of the hourglass surface itself (group, genera, the j = 0 curves, singularities, recovered special curves) |
| 3 | Theorem F: every negative curve on a seven-square surface is defined over Q(ζ24) (Q(ζ8) on 7a, Q(ζ12) on 7f) | **partially known** (the argument is folklore) | The principle "an irreducible curve with C² < 0 is the only effective divisor in its class, so a Galois-invariant class gives a curve over the base field" is standard (classically for lines on cubic and del Pezzo surfaces); not stated as a lemma in the sources read; Stoll-Testa know generators of Pic over Q(i, √2) but draw no such corollary | The application: the fields K_A per configuration, and the corollary on obstruction classes in ⟨−1, 2, 3⟩ |
| 4 | No line, smooth conic or genus-one plane quartic carries infinitely many non-degenerate seven- or eight-square boards over Q (square-class table) | **not found** as a classification; **partially known** for special pencils and curves | MagicNumbers near-miss report (lines through triple points: seventh square is genus 5; Bremner's pattern: no affine/degree-2 formula through the known board); Bremner II (families on six-square surfaces, high-genus seventh condition; one degree-8 family closed by a rank-0 curve); Michaud-Rodgers 2019 (conics over Q(√3) on the hourglass surface); Carlson SEV-10 (genus-5 curves on the hourglass); the owner's earlier squares attack (lines and tangent conics through the known board; already in `prior/squares/`) | The complete classification over Q for 7 and 8 cells, the genus criterion with the square-class refinement, the obstruction table, the quadratic-field families |
| 5a | Each seven-square surface is the étale universal cover of a nodal numerical Campedelli surface with π1 = (Z/2)^3 | **partially known** (classical framework) | Miyaoka 1977, Thm B (as cited by Mendes Lopes-Pardini-Reid 2009): the universal cover of a numerical Campedelli surface with π1 = (Z/2)^3 is a complete intersection of four diagonal quadrics in P^6; Kulikov 2004 and Calabri-Mendes Lopes-Pardini 2005: these surfaces are the (Z/2)^3-covers of P^2 branched on seven lines, with A1 points over triple points allowed (conditions stated there); Carlson's repository (MOONSHOT_WILD, W-3b, 30 Nov 2026): the seven-cell quotients of the magic surface have the numerical invariants of Campedelli surfaces ("whether 'Campedelli' […] holds […] Not done") | The verification for each magic configuration (free action, minimality, nodes, π1), the catalogue of quotients, the double covers of Km(E×E) |
| 5b | Normal form of Bremner's configuration (P, Q with six square conditions); five K3 quotients of degree 4 | **not found** in this form; other birational models of the same configuration exist | Bremner II §2 (Category VII parametrisation (11)–(13), which contains Bremner's square at λ = 13); MagicNumbers `SEVEN_SQUARE_RESEARCH` §1 (two conic parameters t, s and two extra squares R^2 = 1 + w − v, S^2 = 1 + w − 2v) | The (P, Q) normal form, the K3 quotients and their branching |
| 6a | Partial finiteness on `8a` (curves of genus ≤ 1 through ≤ 26 nodes) | **partially known** (method) | BTVA §1.4.3 ("Partial Information"): finiteness of genus-0/1 curves through fewer than r nodes when the corresponding Euler-characteristic count grows cubically | The application to the node-branched double cover of `8a` and the number 26 |
| 6b | Closed routes for seven squares (bigness criteria of quotient-singularity type fail; no map to a curve of positive genus; no irregular node-branched cover) | **partially known** | "No quotient maps onto a curve of genus ≥ 1 (q = 0)": Carlson's repository (W-3b kill test) — immediate from q = 0; the negative results for Bogomolov, BTVA and Roulleau-Rousseau: our first literature pass; the Asega-De Oliveira-Weiss criterion has not been applied to these surfaces in any source found; contrast: the cuboid surface's node-branched cover has q = 4 (Beauville, Prop. 1) | The quotient-singularity-type tests, the contractions of (−2)- and (−4)-curves, the irregularity of node-branched covers |
| 7a | ω₃ (cubic differential), its 3-web and rational first integral, its leaves | **found** | Carlson's repository, `experiments/research-pairing/round16_moonshot/moonshot_m3_bombieri_lang/MOONSHOT_M3.md` §10.4 and §10.6 (29–30 Nov 2026, AI-written, tier D), with `sd_web.py`; used there for rational curves | — (independent re-derivation; the order-1 vanishing along the 64 type-A exceptional curves is implicit there in the orders ν = 5) |
| 7b | Half-space theorem (every genus-1 curve has m_B ≥ m_A) | **not found** | Carlson's §10.6 states only the genus-0 consequence ("every rational curve meeting the 64 exceptional curves over E = 0, α = ±β with total multiplicity at most 5 is a leaf of the 3-web") | The genus-1 statement |
| 7c | The twisted quartic τ ∈ H^0(S^4Ω(−h)) off the nodes and its consequence | **not found** | Carlson's repository has only existence of sections of S^mΩ(−H) for m ≥ 79 by Riemann-Roch (`GENUS1_BOUND.md`), no explicit twisted section | τ and Theorem 7.2 of `nine/genus-one/` |

---

## 1. Picard numbers

**1a. ρ(nine-square) = 426; the published bound.**
- Auel-Singer, arXiv:2609.09351: only v1 (8 Sep 2026) exists (abstract page checked 2026-12-03; `/abs/2609.09351v2`
  returns 404). Theorem 3 reads "The resolution Ṽ has torsion-free geometric Picard group, with geometric Picard
  rank 518 ≤ ρ(Ṽ_Q̄) ≤ 544."
- Singer's code repository (last commit 2026-08-16, "Clarify variety name in Theorem 3 description") contains no
  correction. **Its issue tracker has one open issue**, #1 "IntersectionMatrix.m has 63 positive eigenvalues", by
  GitHub user JorisT78, 2026-10-01, no reply from the authors. Verbatim: "The matrix in `IntersectionMatrix.m`
  appears not to be a valid intersection matrix: it has signature (63, 455, 686). By the Hodge index theorem the
  intersection form on NS of a smooth projective surface has signature (1, rho-1), so the Gram matrix of any
  family of divisor classes has at most one positive eigenvalue. […] I get `1204 True 518` and `63 455`. The rank
  reproduces Theorem 3 exactly". A follow-up comment the same day localises the discrepancy: "Rows 1, 3 and 4 are
  consistent with the Hodge index […] The discrepancy is confined to the 532 preimages of lines. Within those,
  `Comps[801..948]` gives (1, 68, 79) and looks fine, while `Comps[417..800]` gives (37, 111, 236). If that ordering
  is the 384 del Pezzo preimages followed by the 148 cubic ones, this points at the del Pezzo side", with an
  explicit 6 × 6 minor spanning a positive definite plane. The issue does not compute a corrected rank or the
  Picard number.
- Carlson's repository cites "518 ≤ ρ ≤ 544" several times (e.g. `docs/REFERENCES.md`, `G1C.md`) without
  questioning it. Kepler71 quotes Theorem 3 (LITSEARCH) and decomposes H^{2,0}(V) into 84 K3 pieces and 9
  Horikawa pieces ("84 + 27 = 111", `FABLE_BOMBIERI_LANG_V_2026-09-15.md`), without Picard ranks. MagicNumbers
  quotes 518 ≤ ρ ≤ 544 (`auel-singer-assessment-20260912`). No value of ρ other than the Auel-Singer bounds was
  found anywhere.
- Verdict: the exact value is **not found**; that the bound 518 is unsupported is **partially known** (publicly
  flagged on 2026-10-01 by Hodge-index signature, localised to line preimages, not resolved). Cite the issue when
  stating the correction.

**1b. Eight- and seven-square Picard numbers.** No source computes Picard numbers of any X_7 or X_8 (searches
above; also Michaud-Rodgers 2019 for the hourglass, Bremner II for six-square configurations only). The
decomposition of H^2 by characters is standard for abelian covers (Pardini; for this surface sketched by Kepler71
for H^{2,0}). **Not found.**

**1c. The sixteen six-line K3 pieces.** Auel-Singer v1 Table 2 lists ρ of the resolution of each of the sixteen
magic octic K3 surfaces (orbits 1–16 in Bremner's numbering): 20 for orbits 2, 3, 4, 5, 6, 13; 19 for 1, 7, 10, 11,
12, 14, 16; 18 for 8, 9, 15 — the same distribution 6/7/3 as ours, and our Picard report checked agreement case by
case. Auel-Singer, Remark 4.9: "Through personal communication, the authors were made aware that Damiano Testa and
Tony Várilly-Alvarado had independently computed the geometric Picard ranks of all the magic octic K3 surfaces in
2014 using the same method of van Luijk." **Found**; ours is an independent confirmation plus the identification
of the six-line double planes with these K3 surfaces (rational transcendental lattices isomorphic, Auel-Singer
Lemma 4.13 type argument).

## 2. The hourglass surface as a product-quotient

Searches: "product-quotient" / "isogenous to a product" / "quotient of a product of curves" with "line
arrangement", "Kummer cover", "magic"; Bauer-Catanese-Grunewald-Pignatelli (BCGP), *Quotients of products of
curves, new surfaces with p_g = 0 and their fundamental groups*, Amer. J. Math. 134 (2012), arXiv:0809.3420 (read:
Tables 1–2, §6.7); Bauer-Pignatelli, *The classification of minimal product-quotient surfaces with p_g = 0*, Math.
Comp. 81 (2012), arXiv:1006.3209 (downloaded); Bauer-Catanese-Pignatelli survey arXiv:1004.2583 (downloaded);
Beauville, *A tale of two surfaces*, arXiv:1303.1910v2 (read); Stoll-Testa §4 (read); Michaud-Rodgers 2019 (read);
Buell (unreadable scan); the four repositories (`hourglass` greps: Carlson's `hourglass_*` folders are about
prime supports and a genus-5 fibration; `product-quotient` greps: only arguments that the nine-square surface is
*not* a diagonal product-quotient, Carlson `XEXC_GEOMETRY.md` §216 and Kepler71).

- **Closest precedent (the cuboid surface).** Beauville, Prop. 1 (verbatim): "Let C, C′ be two genus 5 curves of
  type (1), and let X be the quotient of C × C′ by the diagonal action of Γ ≅ (Z/2)^2. 1) X is a minimal surface
  of general type with q = 4, pg = 7, K^2 = 32. 2) The involution iX of X defined by the action of Γ+/Γ ≅ Z/2 has
  48 fixed points. The canonical map ϕX : X → P6 factors through iX, and induces an isomorphism of X/iX onto a
  complete intersection of 4 quadrics in P6 with 48 nodes." Abstract: "the surface of cuboids belongs to a
  6-dimensional family" of such intersections. Stoll-Testa §4: "(X × X)/G0 ≅ S̄", X the genus-5 model of X(8),
  over Q(i). The cuboid surface is itself a (Z/2)^6-cover of P^2 branched along seven lines with six triple points
  (`STOLL-TESTA.md`), so "a seven-line Kummer cover with many nodes is a product-quotient" is **known for the
  cuboid configuration**.
- **Campedelli side.** BCGP Table 2, §6.7: a family of product-quotient numerical Campedelli surfaces with
  G = Z4^2 acting on two genus-3 curves with signature (4, 4, 4) and π1 = H1 = (Z/2)^3. Its universal cover is a
  product-quotient with K^2 = 16 (our computation: 8·(3 − 1)^2/2); whether it is (birational to) one of the seven-square surfaces was not checked by
  anyone we found (a lead: the genus-3 curves with (Z/4)^2 action and signature (4,4,4) are Fermat quartics, whose
  field Q(ζ8) matches Theorem F's field for `7a`).
- **The hourglass itself.** No product-quotient description, no genus-9 curves over j = 0 curves, no group
  C4 × C2^2 in any source. Carlson's repository (`hourglass_four_forms`, SEV-10) has a genus-5 fibration of the
  hourglass with Jac(D_P) ~ E1^2 × E3 × E4^2 — a different structure. Michaud-Rodgers has the hourglass surface
  (24 nodes, no lines, 32 conics over Q(√3)) but no product structure.
- Verdict: **not found** for the hourglass; **partially known** as a phenomenon (cuboid surface; BCGP Campedelli
  quotients). Cite Beauville and Stoll-Testa §4 as precedent.

## 3. Theorem F (fields of definition of negative curves)

Searches: web searches for the lemma ("negative self-intersection", "unique effective divisor", "Galois
invariant", "defined over"); Stoll-Testa (every "defined over" occurrence); Poonen-Testa-van Luijk, *Computing
Néron-Severi groups* (search-result summary only); Fermat and Kummer-cover literature (Shioda; Beauville,
*Some surfaces with maximal Picard number*, J. Éc. polytech. Math. 1 (2014), downloaded); the repositories.

- The principle is folklore and its proof is two lines: an irreducible curve C with C^2 < 0 is the unique effective
  divisor in its numerical class, so if σ fixes the class then σ(C) = C. It is the standard reason why the 27 lines
  of a cubic surface (and the exceptional curves of a del Pezzo surface) are defined over the splitting field of
  its Picard group. We found no paper stating it as a numbered lemma in the sources read (a search summary points
  to Lemma 4.1 of arXiv:1609.08648 for a group-action analogue).
- Stoll-Testa: all generators of Pic S are "defined over Q(i, √2)" (proof of Thm 3.4) and they deduce Theorem 3.6
  (Br_1 S = Br Q); they do **not** state that every negative curve on the cuboid surface is defined over
  Q(i, √2), although it follows by the same argument.
- No source applies this to the magic-square surfaces or derives the restriction of obstruction classes to
  ⟨−1, 2, 3⟩.
- Verdict: **partially known** (method folklore; application and corollaries ours). Present it as an application
  of a standard argument, not as a new technique.

## 4. Lines, conics and genus-one quartics on seven- and eight-square surfaces

Searches: Bremner I and II (read in full in the first pass); Boyer 2004 note; Buell (unreadable); Pech (cited);
Pierrat-Thiriet-Zimmermann 2015; Gutierrez (as reported on multimagie); Morgenstern's notes; MagicNumbers
(`near-miss-curves-20260928`, `SEVEN_SQUARE_RESEARCH`, `NONLINEAR_SEVEN_SQUARE_RESEARCH`,
`conic-classification-20260912`); Michaud-Rodgers 2019 (talk and dissertation); Carlson's repository (`NOVELTY.md`
rows SEV-01…SEV-15; `hourglass_four_forms`; `M3-16`, `M3-17` for the nine-square surface); Kepler71 (slope
census, nine-square); Babanskyy aiXiv:2610.00154 (near misses); web search "magic square seven squares surface
curves genus classification".

- What exists: (i) **lines through triple points** of the arrangement, as pencils of six-square boards: MagicNumbers
  found 19 lines through triple points carrying congruent-number fibrations and showed the seventh square is a
  genus-5 condition on each fibre (and impossible on the special fibres); (ii) **the known board**: MagicNumbers
  excludes affine and degree-2 root formulas through it in Bremner's pattern (`NONLINEAR_SEVEN_SQUARE_RESEARCH`),
  the owner's earlier attack excludes lines and tangent conics through it (`prior/squares/`); (iii) Bremner II
  §2 closes one degree-8 six-square family ("this elliptic curve of conductor 48 has rank 0, forcing μ = 0");
  (iv) **over Q(√3)**: Michaud-Rodgers' 32 conics on the hourglass surface; (v) Carlson SEV-10: for fixed P the
  hourglass configurations with two full lines lie on a genus-5 curve D_P with Jac(D_P) ~ E1^2 × E3 × E4^2;
  (vi) for the nine-square surface: no lines (Auel-Singer), exactly 128 conics (MagicNumbers; Carlson),
  genus-1 curves over lines, conics, cubics (Carlson M3-16, M3-17).
- What was not found: any classification of lines, smooth conics or genus-one quartics on X_7 or X_8 over Q, the
  genus criterion with square-class obstructions, or the statement that seven-square families exist over Q(i) and
  Q(√2) (Gutierrez's Q(i) examples are isolated boards, not families; Michaud-Rodgers covers Q(√3) only).
  Babanskyy's "eight square entries" families have only seven equal line sums, a weaker object than the magic
  squares with seven or eight square entries studied here. His interaction surface (three progressions with a
  common variable difference, modulo scale) is the nine-square surface in other coordinates.
- Verdict: **not found** as a classification; **partially known** for the special pencils and curves listed. When
  stating the result, cite MagicNumbers (lines through triple points), Michaud-Rodgers (Q(√3) conics) and Bremner II.

## 5. Campedelli surfaces; Bremner's normal form

Searches: web searches for Kulikov, *Old examples and a new example of surfaces of general type with p_g = 0*
(Izv. Math. 68 (2004), 965–1008; not obtained) and for Mendes Lopes-Pardini-Reid; read: Mendes Lopes, Pardini,
Reid, *Campedelli surfaces with fundamental group of order 8*, Geom. Dedicata 139 (2009), arXiv:0805.0006;
Calabri, Mendes Lopes, Pardini, *Involutions on numerical Campedelli surfaces*, arXiv:math/0511391 (Tohoku Math. J.
2008; journal version not checked); Bauer-Catanese-Pignatelli survey arXiv:1004.2583 (Table 1); BCGP; Carlson's
repository (`MOONSHOT_WILD.md`); the other repositories (no hits for "Campedelli").

- Mendes Lopes-Pardini-Reid, Theorem 1.1 (verbatim): "The surface Y ⊂ P6 is the complete intersection of 4
  quadrics. It is isomorphic to the canonical model of Y." (Y minimal of general type with K^2 = 16, p_g = 7, q = 0
  and a free action of a group of order 8.) "Theorem 1.1 is known if G = Z_2^3 by Miyaoka [Mi], Theorem B; in this
  case there are four linearly independent diagonal quadrics through Y". Corollary 1.2: "Let S be a Campedelli
  surface and π : Y → S an etale cover of degree 8. Then Y is the universal cover of S and the covering group
  G = Gal(Y/S) is the topological fundamental group π1 S." ([Mi] = Y. Miyaoka, *On numerical Campedelli surfaces*,
  in Complex Analysis and Algebraic Geometry, Iwanami Shoten 1977, 113–118; not obtained.)
- Calabri-Mendes Lopes-Pardini, Example 1 (verbatim): "Numerical Campedelli surfaces with torsion Z_2^3. These
  surfaces have two different descriptions: as the quotient by a free Z_2^3-action of the intersection of four
  quadrics in P6 (cf. [Mi], [Re1]) and as Z_2^3-covers of P2 branched on 7 lines (cf. [Ku])." Assumptions: "1) at
  most three of the D_g pass through the same point; 2) if D_g1, D_g2, D_g3 pass through the same point, then
  g1 + g2 + g3 ≠ 0." Then "X has a rational double point of type A1 over P", K_X is ample. Their Cases 2–4 (one,
  two, three triple points) give involutions whose quotients are rational, with "a free pencil of hyperelliptic
  curves of genus 3 with three double fibres on S" from the lines through a triple point; Remark 5.2 excludes four
  triple points of the special kind. Nothing on rational points or arithmetic.
- So: "a complete intersection of four diagonal quadrics in P^6 with a free (Z/2)^3-action is the universal cover
  of a numerical Campedelli surface, and these are the seven-line (Z/2)^3 covers, nodal over triple points" is
  **classical** (Campedelli 1932, Miyaoka 1977, Kulikov 2004, CMP 2005, MPR 2009). Carlson's repository computed
  the numerical invariants of the seven-cell quotients of the magic surface (W-3b, verbatim: "71 of the 144 have
  only rational double points and then p_g = q = 0, K^2 = 2, the invariants of a numerical Campedelli surface
  (classically: (ℤ/2)^3-covers of the plane branched on seven lines)"). Ours: the check of conditions 1)–2), the
  free action and π1 for each magic configuration, and the arithmetic consequences.
- Normal form: see table row 5b. Bremner II §2, Category VII: "(12) was searched for solutions also satisfying at
  least one of the equations (13). The only solution (up to symmetry) occurred at λ = 13 with (p, q) = (9, 2)";
  MagicNumbers `SEVEN_SQUARE_RESEARCH` §1: "Seven specified entries are squares only if rational numbers R, S
  satisfy R^2 = 1 + w − v, S^2 = 1 + w − 2v". Both are explicit birational models of the same configuration;
  the (P, Q) form with its six square conditions and the five K3 quotients were not found.

## 6. Eight squares: partial finiteness; closed routes for seven squares

- BTVA §1.4.3 (verbatim, from our first pass): "if the set S consists of ℓ isolated A1 singularities, and if for
  some 0 ≤ r < ℓ there is a constant C > 0 such that χ(Y, S^mΩ^1_Y) + ℓχ^1(s, S^mΩ^1_Y) + rχ^0(s, S^mΩ^1_Y) ∼ Cm^3,
  then X contains only finitely many genus 0 or 1 curves that pass through less than r singularities of type A1."
  The `8a` result is this criterion applied to the node-branched double cover of `8a` (whose construction mirrors
  Carlson's G1-Z for the nine-square surface). No source applies it to any eight-square surface. Verdict:
  **partially known** (method), application ours.
- Closed routes: no source applies quotient-singularity bigness criteria (Asega-De Oliveira-Weiss type) to these
  surfaces; "no map to a curve of positive genus" is immediate from q = 0 and is stated in Carlson's W-3b; the
  irregularity of node-branched covers is not discussed anywhere for magic surfaces, while for the cuboid surface
  the node-branched cover has q = 4 (Beauville, Prop. 1) — so the negative answer here is a genuine difference
  from the cuboid case. Verdict: **partially known**.

## 7. The nine-square surface: ω₃, the half-space theorem, τ

Searches: greps of Carlson's repository for `ω₃`, `omega_3`, `omega3`, `3-web`, `half-space`, twisted sections
(`O(−H)`, `S^mΩ(−H)`); Kepler71 (`omega` hits are about a different object, quadratic Chabauty); aiXiv/arXiv
searches above; BTVA; Carlson's paper (Remarks 9.1–9.2 mention only ω₄ and its square).

- **ω₃ is in Carlson's repository**, not in the paper. `MOONSHOT_M3.md` §10.4 (verbatim): "ω_3 = [ u₀³ − a db³ +
  b da³ ] · √((1−a²)(1−b²)) / D" "(In the coordinates w₀ = α dβ − β dα, w₁ = β dE − E dβ, w₂ = E dα − α dE the
  numerator of ω_3 is E w₀³ + α w₁³ + β w₂³.)" "ω_3 spans the only non-zero piece of degree 3 (all 256 characters
  scanned). It is regular on the smooth locus of V; ν = 3, 5, 3, 3, 5, 3, 1, 1 at the eight triple points, so it is
  regular on Ṽ except for simple poles along the 64 exceptional curves over the two points E = 0, α = ±β". §10.6
  (verbatim): "every rational curve meeting the 64 exceptional curves over E = 0, α = ±β with total multiplicity at
  most 5 is a leaf of the 3-web u₀³ = a db³ − b da³. This web is integrable too: (u²−1)p²/(u²(p²−1)) is a first
  integral, the leaves are the duals of the quartics p²(u²−1) = C u²(p²−1) and twelve lines". `ERRATUM_M3.md`
  confirms the pole statement; `p18_retest/controls.py` uses ω₃ as a negative control. The first integral κ₃ of our
  report is the same function. So the "Carlson's ω₃" credit in `nine/genus-one/REPORT.md` is correct; the exact
  location is the repository file above (AI-written, tier D, "not read by a person"), not the aiXiv paper.
- **Half-space theorem:** not stated there; Carlson's use of ω₃ is for rational curves with bounded incidence.
  The genus-1 statement m_B ≥ m_A was not found anywhere.
- **τ:** not found; the repository only proves existence of sections of S^mΩ(−H) for m ≥ 79 by Riemann-Roch.

## 8. The Bauer-Catanese-Grunewald-Pignatelli lead (§2 above)

**Source.** I. Bauer, F. Catanese, F. Grunewald, R. Pignatelli, *Quotients of products of curves, new surfaces with
p_g = 0 and their fundamental groups*, Amer. J. Math. 134 (2012), 993–1049, arXiv:0809.3420, §6.7 (verbatim,
with their legend from §6: "G: here we write the Galois group G; Ti: here we specify the respective types of the pair
of spherical generators of the group G; S1, S2: […] the first [second] set of spherical generators; H1: the first
homology group of the surface; π1: the fundamental group of the surface; H: the generators of the preimage H of the
diagonal of G × G; and their images in the fundamental group H/Tors(H)"):

    6.7. K^2 = 2, Galois group Z_4^2:
      G: Z_4^2
      Ti: (4, 4, 4) and (4, 4, 4)
      S1: (1, 3), (1, 0), (2, 1)
      S2: (3, 2), (0, 1), (1, 1)
      H1: Z_2^3
      π1: Z_2^3
      H: H1 := c1 d2 d1^{-1}, H2 := c2 c1^{-1} d2, H3 := c1 d1^{-1} d2
         H1 ↦ (1,0,0), H2 ↦ (0,1,0), H3 ↦ (0,0,1)

(Residue-class bars dropped; exponents read on the page image, p. 38, because the text layer loses them.) Construction: C1,
C2 are (Z/4)^2-covers of P^1 branched at three points with local monodromies given by S1, resp. S2 (each triple
sums to 0 in Z_4^2); by Riemann-Hurwitz g(C_i) = 3 (Table 2 lists g1 = g2 = 3), so each C_i is the Fermat quartic
with a (Z/4)^2-action; X = (C1 × C2)/G with the diagonal action. Their §5 search keeps only such X (verbatim: "we only take into consideration the
surfaces whose singular locus consists of exactly t = 8 − K^2 nodes"), so **X has 6 nodes**; and "K_S^2 = K_X^2 =
8(g1−1)(g2−1)/|G|" (Remark 5.1) = 8·4/16 = 2. Bauer-Pignatelli, *The classification of minimal product-quotient
surfaces with p_g = 0*, Math. Comp. 81 (2012), arXiv:1006.3209, Table 2, lists for K_S^2 = 2 a single row with
π1 = Z_2^3: "2  1/2^6  4^3  4^3  Z_4^2  1  Z_2^3  Z_2^3" (Sing X = six points 1/2(1,1)).

**Verdict on the lead: it is not a seven-square surface.** The universal (degree-8, étale) cover of the
resolution S of this X contains 8 copies of each of the 6 nodal (−2)-curves, so its canonical model has
**48 nodes**; every seven-square surface has 16, 24, 32 or 40, and the number of A1 points of the canonical model is
an invariant (`STOLL-TESTA.md` §4). 48 is the cuboid count; that the BCGP 6.7 surface is the Campedelli quotient of
the cuboid surface is plausible (the Fermat quartic is the modular curve X(4), and Stoll-Testa's
X(8)/G0 ≅ X(4)) but **not checked** (our inference). Consequence for the hourglass: Bauer-Pignatelli's Table 2 has no
minimal product-quotient surface with p_g = 0, K^2 = 2 and π1 = (Z/2)^3 other than this 6-nodal one; the Campedelli
quotients of the seven-square surfaces (2–5 nodes) are therefore **not** unmixed product-quotient surfaces in
their sense. For `7f` this means the free (Z/2)^3-action does not lift to an unmixed action on H1 × H2 compatible
with the product structure, or the lift has a different form (mixed action, or a basket the classification
excludes) — a consistency check for the hourglass track (our reading of the tables; status `open`).

## 9. Results delivered after the audit

Searches as in the header, plus greps of the four repositories and of the MagicNumbers archive for `Chevalley`,
`twist`, `tangent to`, `triple point`, `cubic`; Babanskyy aiXiv:2610.00154.

| Result | Verdict | Prior sources | What remains ours |
|---|---|---|---|
| Lemma F / Proposition 4: obstruction constants are the products of cell values at a crossing point; no crossing point has all non-zero cell values in one square class | **partially known** | Lemma F itself is elementary (evaluate an identity f = κh^2 at a point). The mechanism was used by MagicNumbers for lines through triple points (`near-miss-curves-20260928`, verbatim: "The genus could drop only on a fiber where that branch point meets another. Then the two vanishing linear forms are proportional on the line. Their ratio is its value at the triple point, which is 1/2, and that is not a square. So those fibers carry no seven-square boards.") | The general statement for all crossing points and all relations, the table `ARRANGEMENT-CLASSES.md`, the explanation of 53 of 71 curves |
| Lemma T: κ for two cell lines tangent to a conic is 2·(1,i,j)_c adj(M) (1,i,j)_c′ | **partially known** (splitting), formula **not found** | That a curve tangent to branch lines splits or becomes a (−2)-curve in the double cover is classical (Hunt, §5.2.1, verbatim: "Suppose there is a conic which is tangent to all six lines. Then the inverse image of this quadric is a P1 , which, as is easily checked, has self-intersection number 4 − 6 = −2"); the explicit square-class formula was not found | The formula and its use on 1,593 tangent pairs |
| Theorem P (no trivial patterns off S = 0, D = 0, S = ±D) | **not found** | — | All of it |
| Explicit Chevalley-Weil twists of the Campedelli quotients (512 twists per L, primes −1, 2, 3); counts 31, 40, 39, 34, 34, 19, 41, 36 of locally soluble twists | **partially known** (method) | Chevalley-Weil is classical; MagicNumbers `explicit-descent-cover-20260914` for the *nine*-square surface (verbatim: "Every hypothetical solution lifts to a twist of an explicit cover built from square roots of 88 functions." and "Infinitely many of these twists have local solutions everywhere, so local tests cannot reduce them to a finite list."); Carlson's repository (`MOONSHOT_M3.md` §1, `experiments/research-pairing/xexc_prior_art/PRIOR_ART.md`, line 419): Chevalley-Weil gives no finite set of twists for the nine-square surface (simply connected; covers not étale) | The étale Campedelli covers, the finite explicit twist list, the local counts, the non-degenerate points on non-trivial twists |
| No curve of genus ≤ 1 on a seven- or eight-square surface has a plane cubic as image (Theorem BC6) | **not found** for 7, 8 cells; **known** for 9 cells | Nine cells: the owner's earlier heights census (`prior/heights/`, refereed here) and Carlson's repository M3-16, M3-17 (lines, conics, cubics for genus 1 on X_9) | The seven- and eight-cell census |
| Mordell-Weil rank exactly one over Q(p) of the case-1 section group on the elliptic K3 quotient of `7b`, generated by the known section (specialisation at p = 11) | **not found** | No source treats the K3 quotients of the seven-square surfaces; the nearest rank computations are on other elliptic surfaces (Bremner I §2: rank 2 over C(λ) for λ(λ^2 − 1)Y^2 = X(X^2 − 1); Bremner II §3: rank 2 on Category III) | All of it |

## 10. Results delivered in the third round

Searches: the cached sources of `BIBLIOGRAPHY.md` (Rabern, Pierrat-Thiriet-Zimmermann, Bremner I/II, Boyer's
pages and drafts, Sallows, Chaffin, Michaud-Rodgers), L. Pech, *Carrés magiques 3 × 3 de carrés* (multimagie.com,
1 Dec 2006), the MagicNumbers archive (213 documents), the four public repositories, Bruin-Thomas-Várilly-Alvarado,
Crossref and web searches for "magic hourglass" finiteness and for finite-field census plus lifting. Not obtained:
Robertson 1996 (Math. Mag.), LaBar 1984 (problem statement only, per Wikipedia), Buell 2004 (scan unreadable).

### 10a. Theorem L (`seven/marks/PART2.md` §2), piece by piece

| Piece | Earliest statement found | Verdict |
|---|---|---|
| Entries of a primitive nine-square board are odd | Rabern, manuscript July 2002 (Rose-Hulman Undergrad. Math. J. 4 (2003)), Theorem 1.1: "All entries of the magic square must be odd." For the hourglass centre: Pech 2006, p. 2: "on supposera toujours que a est impair" after proving that an even centre forces all entries even | **known** |
| Entries ≡ 1 mod 24 and magic sum ≡ 3 mod 72 (nine squares, primitive) | Pierrat-Thiriet-Zimmermann, note of 13 Mar 2015, Lemma 1: "For any magic 3 × 3 square of squares which is primitive, the corresponding sum must be s = 3 mod 72, and the (square) elements must be 1 mod 24." (cited by Wikipedia as Zimmermann 2015; formalised in Carlson's repository as `IsMSS.sq_emod_24`, `IsMSS.sum_emod_72`) | **known** |
| The same for every seven-square configuration | Pierrat-Thiriet-Zimmermann 2015, Remark 2: "Surprisingly, despite relaxing two constraints, for both problems we get exactly the same conditions than in Lemma 1. In fact for all problems 7.I to 7.VIII from [1] we got the same constraint: all square elements must be 1 mod 24." ([1] = Boyer's 2004 search draft, whose 7.I–7.VIII are the eight seven-square configurations.) Proof by enumeration modulo 8 and 9. "24 divides S and D" follows from it (differences of kept cells) | **known** (as a mod-24 statement) |
| The p-adic form: (i) ⇔ (ii) ⇔ (iii) with the balls 8Z₂, 3Z₃, and "locally at 2 and 3 seven squares are nine squares" | Not found as a statement. Pierrat-Thiriet-Zimmermann's "exactly the same conditions" is its shadow modulo 8 and 9. Related, for twists on another surface: Kepler71 `SUMMARY_2026-09-12.md` (entry of 26.09), verbatim: "и ≡ 1 (mod 24); при 2 и 3 подъём автоматический" ("and ≡ 1 (mod 24); at 2 and 3 the lift is automatic"), about residual square classes of the eight-product grid | **partially known** |
| Filter for curves: `24 | F(1,0,0)`; constant cell ratios have square-free part ≡ 1 mod 24 | Not found | **not found** |
| `⟨−1, 2, 3⟩ → Q₂*/Q₂*²` is an isomorphism | Textbook (Q₂*/Q₂*² has representatives ±1, ±2, ±5, ±10); in this repository first in `search/low-degree/PART2.md`, Proposition L | **known** (standard) |

### 10b. Constant-class curves (`seven/marks/PART2.md` Theorem 1.4, Corollary 1.6)

- **The model.** A board with two complete rows is two 3-term progressions of squares with the same difference, i.e.
  two points of one congruent-number curve. This is classical: MagicNumbers `near-miss-curves-20260928`, verbatim:
  "A mask-B board is two 3-term progressions of squares with the same difference v […] So the fiber is a
  2-covering of y²=x³−v₀²x. That is the classical link between magic squares of squares and congruent numbers
  (Robertson; Bremner)." (Robertson 1996 not obtained; the link is credited there.)
- **Lines through the triple point (one constant class).** MagicNumbers (same note) found 19 such lines as "the
  congruent-number fibration" and proved "only finitely many seven-square boards per fiber" (genus-5 double
  covers). This is the special case of Corollary 1.6 for pencil fibres.
- **Theorem 1.4** (the classification over Q̄ of non-degenerate genus ≤ 1 curves of constant class: 11 lines,
  3 conics, 2 quartics, 1 quintic) and **Corollary 1.6** for arbitrary curves: **not found**.

### 10c. The hourglass `7f` (`seven/hourglass/REPORT.md`)

- **Known.** P. Michaud-Rodgers, *Magic Squares of Squares*, MA4K9 dissertation, Warwick (2019), §5.2: "Theorem 5.5.
  The variety H ∈ P6 is of dimension 2 and degree 16. It contains no lines. It has 24 singular points"; projecting
  from `d` gives "32 distinct lines" in P⁵, each lifting to "a conic lying on H", e.g. the parametrisation (15) with
  centre `(2/3)(a² + b² + ab)`, defined over Q(√3), with no rational points ("Unfortunately, since α = 1/√3 ∉ Q,
  this conic will not pass through any rational points on our surface, and checking the other 31 lines leads to
  the same conclusion"; read on the page image, p. 32; the text layer garbles α), and a degree-4 curve on H from
  a second projection. These are the hourglass conics over `4(S² ± SD + D²) = 3m²` of the hourglass and census reports. He states: "It is unknown whether a magic
  hourglass with seven distinct integer entries exists." No finiteness statement.
- **Not found:** the abelian `Z/4 × Z/2 × Z/2`-cover of P¹ × P¹ branched along the 4 × 4 grid (the base form of
  the product-quotient of §2 above); the classification of genus ≤ 1 curves of bidegree (1, d) including the six
  genus-one graphs over Q(√3); the relatives result (`7a`, `7c`, `7f`); the S-integral finiteness Theorem 4.1. No
  finiteness statement of any kind for magic hourglasses was found (Buell 2004 and Pech 2006 are searches;
  Pierrat-Thiriet-Zimmermann §2 extends the Buell-Pech families). The method of Theorem 4.1 (Chevalley-Weil plus
  Hermite plus Faltings on a cover by a product of curves) is standard; the statement is ours.

### 10d. Finite-field census with a reduction lemma (`search/ff-census/REPORT.md`)

- **Method precedents (partial).** Reducing mod p, finding rational curves over F_p and lifting them is the
  construction method of F. Bogomolov, B. Hassett, Y. Tschinkel, *Constructing rational curves on K3 surfaces*,
  Duke Math. J. 157 (2011), 535–550, doi:10.1215/00127094-1272930 (existence, not classification). Finding
  solutions over a finite field and lifting them p-adically after a tangent-space test is the method of
  H.-C. Graf v. Bothmer, *Finite field experiments* (arXiv:0710.4268, with an appendix by S. Wiedmann). In this
  project, the owner's earlier cube attack (`prior/cubes/`).
- **Not found:** a published classification of all rational curves of bounded degree on a given surface by
  complete enumeration over several F_p with a reduction lemma (Theorems R, R'), nor Theorems G, N, E.
- **Known pieces of the output:** the Q(√3) conics of `7f` (Michaud-Rodgers, 10c); the `7g` and `7d` near misses
  are this repository's own earlier results.

### 10e. Symmetric differentials on seven- and eight-square surfaces (`surfaces/differentials/REPORT.md`)

- **Method known.** Bruin-Thomas-Várilly-Alvarado (Algebra Number Theory 16 (2022)) compute explicit symmetric
  differentials on singular surfaces and deduce that rational curves meet the singularities often; abstract:
  "On the surface classifying perfect cuboids, our methods show that rational curves, again apart from some
  well-known ones, must pass through at least seven singularities", and "the surface parametrizing 3 × 3 magic
  squares of squares [is] algebraically quasi-hyperbolic". Carlson's ω₄ is the nine-square instance.
- **Not found:** any computation for the seven- or eight-square surfaces. The vanishing for 1 ≤ m ≤ 8
  (Theorem 4), the three trivial-character quartic webs, and the `8a` statement (Theorem 6: rational curves meet
  the exceptional curves at least 4 times; the node-branched double cover contains no rational curve) are new as
  far as these searches go. The `8a` statement has the same form as BTVA's Theorem 1.2 for the cuboid surface.

### 10f. Explicit Picard generators and invariant ranks (`surfaces/picard/REPORT.md` §§L, G)

- **Method known.** Picard lattices generated by explicit curves, Galois-invariant sublattice and saturation:
  Stoll-Testa (cuboid surface, Theorem 3.4 and Proposition 5.1), Auel-Singer (nine-square surface, the rank-518
  matrix of §5). Eigenspace (character) decomposition of the classes of split curves: standard for abelian covers
  (Pardini 1991, Proposition 4.1 for the sheaves; the class formula is elementary).
- **Not found:** explicit generators of NS for any seven-square surface; the Galois-invariant ranks 33, 32, 32, 32,
  30, 36, 31, 30; Lemma L1's intersection formula through the eigenspaces; Proposition G1 and Corollary G2.
- Auel-Singer, Remark 4.9, credits Testa and Várilly-Alvarado with an unpublished 2014 computation of the ranks of
  the sixteen octic K3 surfaces only ("independently computed the geometric Picard ranks of all the magic octic K3
  surfaces in 2014 using the same method of van Luijk"); nothing on the seven-square surfaces.

| Result | Verdict | Prior sources | What remains ours |
|---|---|---|---|
| Theorem L (2-, 3-adic balls; seven squares = nine squares locally) | **partially known** | Rabern 2002 Thm 1.1; Pierrat-Thiriet-Zimmermann 2015 Lemma 1, Remark 2 | The p-adic equivalence, Corollary L1 (`24 | F(1,0,0)`), Proposition L3 |
| Theorem 1.4, Corollary 1.6 (constant-class curves; finitely many boards per class) | **model known**, results **not found** | Robertson, Bremner (via MagicNumbers); MagicNumbers' pencil-fibre finiteness | The classification and the corollary for all curves |
| Hourglass as a grid cover of P¹ × P¹; bidegree-(1, d) classification; Theorem 4.1 | **partially known** | Michaud-Rodgers 2019 Thm 5.5 and the 32 conics over Q(√3) | The model, the six genus-one graphs, the relatives, the S-integral finiteness |
| Finite-field census with reduction lemma | **method partially known** | Bogomolov-Hassett-Tschinkel 2011; von Bothmer, Finite field experiments | The reduction lemma, the census, Theorems G, N, E |
| Symmetric differentials on X_7, X_8; `8a` Theorem 6 | **method known**, results **not found** | Bruin-Thomas-Várilly-Alvarado 2022; Carlson | All results |
| Explicit Picard generators, invariant ranks (§§L, G) | **method known**, results **not found** | Stoll-Testa; Auel-Singer | All results |
