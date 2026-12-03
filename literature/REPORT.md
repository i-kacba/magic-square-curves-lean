# Literature review: magic squares of squares and low-genus curves on their surfaces

Track: `literature`. Started 2026-12-03. Every statement below was read at the primary text unless the entry
says otherwise; quotations are verbatim (mathematical symbols transcribed to plain text or LaTeX-light where the
source is typeset). Status labels follow the project convention: `written proof, independently refereed`
(peer-reviewed publication), `written proof, unrefereed` (preprint or report), `computer algebra / numerics only`,
`conditional`, `open`.

Notation used in our comments (not in the quotes): the magic square is m + iS + jD, (i, j) in {-1,0,1}^2;
X_k is the (Z/2)^(k-1)-cover of the plane P^2_(m:S:D) branched along k chosen cell lines, a complete
intersection of k - 3 quadrics in P^(k-1). The nine-square surface X_9 is the surface V of Auel-Singer and
Carlson and X_ms of Bruin-Thomas-Várilly-Alvarado.

## Outcome first

1. **The nine-square surface is already known to carry only finitely many curves of geometric genus 0 or 1**
   (Bruin-Thomas-Várilly-Alvarado, Algebra Number Theory 2022, Theorem 1.5; peer reviewed). The proof is a
   non-explicit count of symmetric differentials from the 256 nodes; no list is given. The open questions on
   X_9 are therefore *which* curves, not *whether finitely many*.
2. **Known low-genus curves on X_9:** the 256 exceptional curves (genus 0, after resolution), the 128 conics
   (genus 0; squares with at most three distinct entries), and 16 curves of genus 1 over the centre line
   m = 0 (Auel-Singer, Prop. 3.3; each isomorphic over Q(i) to y^2 = x^3 - x). Carlson (aiXiv, AI-derived,
   unrefereed) claims the genus-0 list is complete; genus 1 is open there.
3. **No published result classifies curves of genus 0 or 1 on the seven- or eight-square surfaces.** BTVA's
   node-count criterion does not reach them (see sections A.3, B.1, B.3; our arithmetic: at most 40 resp. 96 nodes,
   against thresholds 73 resp. 145). See "Gaps".
4. **Enigma 1 (Boyer) is open and its €1,000 prize is still listed** on multimagie.com (page last modified
   2020-06-02/04). Exhaustive seven-square searches: Chaffin (square centre cell up to 10^28, non-square centre
   up to 10^14, ~2008, reported 2019); MagicNumbers (square centre root up to 10^8, non-square centre up to
   5·10^10, 2026). Bremner's 1999/2001 example remains the only one.
5. **Genus 1 on X_9: a degree bound d ≤ 152 for plane images of genus-1 curves**, from Carlson's public
   repository (AI-written, unrefereed): a double cover of X_9 branched exactly at the 256 nodes
   (K^2 = 1152 > c2 = 768) plus Miyaoka, Publ. RIMS 44 (2008), Theorem 1.3 (i) and Remark G. We obtained
   Miyaoka's paper, confirmed Remark G verbatim, checked the argument line by line and reproduced the bound
   exactly (`MIYAOKA.md`, `miyaoka_bound.py`): no significant issues; the step still to referee is the
   node-branched double cover. The same method gives partial bounds on the 96-node eight-square surface and
   nothing on the seven-square surfaces.
6. **The conditional finiteness theorem (section C.2) is prior art**, not new: Stoll-Testa §7 for cuboids;
   Kepler71's note of 14 Sep 2026 and Carlson's repository (C1) for this surface. We give an exact draft and
   list what it does not give.
7. **The closest model for X_7 is the perfect-cuboid surface** (4 quadrics in P^6, K^2 = 16 < c2 = 80, 48
   nodes): even there, finiteness of genus-≤1 curves is open (Stoll-Testa Question 7.5, accepted Sep 2026).
   Their Picard-lattice method is the realistic template for classifying low-degree curves on X_7
   (digest: `STOLL-TESTA.md`; the cuboid surface is itself a Kummer cover of the plane branched along seven
   lines with six triple points, and is not isomorphic to any seven-square surface).
8. **Curves of genus 0 on a seven-square surface are known over a quadratic field.** Michaud-Rodgers
   (Warwick dissertation, 2019) found 32 conics over Q(√3) on the magic-hourglass surface (configuration 7.I),
   giving a one-parameter family of hourglasses with seven distinct square entries over Q(√3), and curves of
   degree 4 over Q(i, √3). Over Q, the only known seven-square example is still Bremner's (configuration 7.IV).
   Section E lists, per configuration, what is known and what has been searched.

The sections below are ordered as requested: A (core papers), then B (methods that transfer),
C (conjectures and the conditional theorem), D (other rings, near misses), E (the eight seven-cell
configurations), Gaps. Separate digests: `MIYAOKA.md`, `STOLL-TESTA.md`.

---

## A. Core sources

### A.1 Carlson, "Rational curves on the surface of 3×3 magic squares of squares" (aiXiv:2612.00004v1)

- **Citation.** Drew Carlson, *Rational curves on the surface of 3×3 magic squares of squares*,
  aiXiv:2612.00004, version 1, submitted 2026-12-01T04:57:15Z (paper dated "30 November 2026"), 22 pages,
  licence CC BY 4.0, MSC 14J29, 11D41, 14G05. URL: https://aixiv.online/abs/2612.00004 (PDF
  https://aixiv.online/pdf/2612.00004v1, LaTeX source https://aixiv.online/src/2612.00004v1).
- **Where it lives.** aiXiv (https://aixiv.online) is "open archive & community for AI-assisted research",
  not arXiv. The record's metadata: `contribution_level: ai-derived`, `reproduction_status: unverified`,
  "Not fully lean-checked; verification is in progress", no reproduction reports, no comments.
  The site's priority record gives `sha256:1211b25ac0b1d0ecc52748a0041d80f9c49b1446bdb5ddf8918e97469da04b98`
  over the LaTeX source; the source we downloaded has exactly this hash.
- **Repository discrepancy.** The aiXiv page says "No repository linked", but the paper's bibliography item
  [Repo] cites https://github.com/drew2apps/magic-square-of-squares-lean "at commit e3c8fb6 (release v0.8.0,
  tip of the public main branch, verified 30 November 2026)", and Remark 9.2 refers to a later release 0.8.1.
- **Peer review.** None. Status of its claims for us: `written proof, unrefereed` (with exact computations
  reported in SymPy, PARI/GP and Magma). Line-by-line verification is another track's job.
- **Main statements (verbatim, from the LaTeX source).**

  > **Theorem 1.1.** Let k be an algebraically closed field of characteristic 0. The irreducible curves of
  > geometric genus 0 on Ṽ are exactly
  > (1) the 256 exceptional curves E_q, and
  > (2) the strict transforms of the 128 conics of V ⊂ P^8 lying over the lines α=0 and β=0 of P^2, 64 over
  > each (Lemma 2.3); the points of those over α=0 are the magic squares with entries among E−β, E, E+β, and
  > similarly for β=0.
  > Equivalently, the irreducible curves of geometric genus 0 on V itself are exactly these 128 conics; in
  > particular V contains no rational curve of degree ≠ 2 in P^8.

  > **Corollary 1.2.** Let K be a field of characteristic 0 and s an indeterminate.
  > (1) Let g ≠ 0 and z_c ∈ K(s), not all z_c zero, be such that (g z_c^2)_{c∈I} is a magic square. Then
  > either there are h ∈ K(s) and a_c ∈ K, not all zero, with z_c = h a_c for all c (the family is constant up
  > to a common factor), or z_c^2 = E + jβ for all c = (i,j), or z_c^2 = E + iα for all c, with E, α, β ∈ K(s);
  > in the last two cases the nine entries take at most three distinct values. In particular there is no
  > one-parameter family of 3×3 magic squares of nine distinct squares over K, rational in the parameter,
  > that is non-constant up to a common factor.
  > (2) (First proved in [MN26]; for lines, [AS26, Prop. A.1].) Over K̄, V contains no line and exactly 128
  > irreducible conics.

  > **Remark 1.3.** Theorem 1.1 does not decide whether a magic square of nine distinct squares exists: such a
  > square lies on no rational curve of V, but it may lie on a curve of genus ≥ 1 or on no curve of low genus.

  Carlson's layout is Lucas' form with entries ℓ_c = E + iα + jβ, identical to ours with (E, α, β) = (m, S, D).
- **Method (from the abstract and §1.4).** An explicit symmetric 4-differential ω_4 ∈ H^0(Ṽ, S^4 Ω), regular
  on the resolution; every rational curve maps to a cell line or an integral curve of the planar 4-web
  η_4 = 0; the web has the rational first integral κ = c_1(c_1^2 − c_0^2)/(c_2(c_2^2 − c_0^2)) in the
  coordinates of the tangent line; its rational integral curves are 15 lines and 2 conics; genera follow by
  Riemann-Hurwitz for (Z/2)^r-covers of P^1.
- **Genus 1 (verbatim, Remark 9.1).** "The 16 curves of genus 1 over E=0 [AS26] are the only curves of genus 1
  on Ṽ in [AS26]. On every curve of genus 1, ω_4|_C is a constant times (dz)^4; whether this restricts curves
  of genus 1 beyond what Riemann–Hurwitz gives is not known to us, and nothing here uses it. A second regular
  symmetric differential would give further constraints; there is none other than ω_4^2 for m ≤ 9
  (Remark 9.2: computed modulo a prime, by one program)."
- **Self-declared limits (aiXiv record).** "The converse of the node-regularity criterion (Lemma 3.3) is false;
  a counterexample was found in review, so the proof uses only the 'if' direction." "The Magma runs were not
  rerun in the final revision round."
- **Relevance.** Stage I target. For us the reusable parts are: the arrangement lemma (8 triple points, 12
  double points; Lemma 2.1), the local structure of the cover (Lemma 2.2: nodes exactly over triple points,
  32 per triple point), the symmetric-differential/web method (applies verbatim to any sub-cover X_k whose
  branch lines include the relevant triple points), and Remark 4.2 (consistency check on the genus-1 curves).
- **Reuse.** The 4-web and its first integral are defined on P^2 and do not depend on k: whether ω_4 (or a
  twist) descends to/regularises on X_7 or X_8 is a concrete question for the geometry tracks. Pulled back
  from X_k to X_9 the differential exists, but regularity on X_k needs the local criterion of Carlson §3 at
  the branch lines that are *released*, where the local exponents change.

### A.2 Auel-Singer, "The algebraic geometry of 3-by-3 magic squares of squares" (arXiv:2609.09351v1)

- **Citation.** Asher Auel and Benjamin Singer, *The algebraic geometry of 3-by-3 magic squares of squares*,
  arXiv:2609.09351v1 [math.AG], submitted 8 September 2026, 43 pages, MSC 14G05, 14J29, 14J28, 14Q10,
  14J50. Only version 1 exists (checked 2026-12-03). URL: https://arxiv.org/abs/2609.09351.
- **Peer review.** Preprint ("Comments welcome!"). Status: `written proof, unrefereed`; several statements
  rest on Magma computations whose code is in [57] = B. Singer, GitHub repository (no URL printed in v1).
  The authors state that Claude Opus 5 was used for editing only.
- **Main statements (verbatim).**

  > **Theorem 1 (Geometric Automorphism Group).** The geometric automorphism group Aut(V_Q̄) ≅ Aut(Ṽ_Q̄) is
  > isomorphic to the finite group G ≅ D4 ⋉ (μ_2^9)/μ_2 of order 2048. Its action on V is by coordinate sign
  > changes in the ambient P^8 and symmetries of the square, and its action on Ṽ is obtained by lifting to the
  > minimal resolution.

  > **Theorem 2 (Hodge Numbers, Betti Numbers, and Chern Numbers).** The complex manifold Ṽ^an is simply
  > connected and has Hodge diamond [h^{0,0}=1; h^{1,0}=h^{0,1}=0; h^{2,0}=111, h^{1,1}=544, h^{0,2}=111;
  > h^{2,1}=h^{1,2}=0; h^{2,2}=1]. This gives Betti numbers b0 = b4 = 1, b1 = b3 = 0, b2 = 766. Furthermore,
  > the singular cohomology of Ṽ^an is torsion-free, and the Chern numbers are c1^2(Ṽ^an) = 576 and
  > c2(Ṽ^an) = 768. The lattice H^2(Ṽ^an, Z) with the intersection pairing is odd and unimodular of signature
  > (223, 543), hence isomorphic to ⟨1⟩^⊕223 ⊕ ⟨−1⟩^⊕543.

  > **Theorem 3 (Picard Rank).** The resolution Ṽ has torsion-free geometric Picard group, with geometric
  > Picard rank 518 ≤ ρ(Ṽ_Q̄) ≤ 544.

  > **Lemma 1.1.** The resolution Ṽ is of general type. [Proof: ω_V° ≅ O_V(3) by adjunction; nodes resolved
  > crepantly.]

  > **Proposition 2.2 ([12] = BTVA).** For a complete intersection X of n − 2 quadrics in P^n, its Chern numbers
  > are given by the formulas c1^2(X) = (n − 5)^2 2^(n−2), c2(X) = χ_top(X) = (n^2 − 7n + 16) 2^(n−3).

  > **Proposition 3.1.** The nondistinct locus Z ⊂ V decomposes into Z3 ∪ Z5 ∪ Z7, where each component Z_i
  > generically corresponds to squares with i distinct entries. All irreducible components of Z are smooth
  > geometrically connected curves defined over Q whose degree and genera are given by the following table:
  > [#components 128 / 32 / 16; genus 0 / 5 / 49; degree 2 / 8 / 32]. In particular, Z has 176 irreducible
  > components in total.

  > **Proposition 3.3.** The M = 0 hyperplane section decomposes, over Q(i), into the union of 16 smooth elliptic
  > curves all isomorphic to y^2 = x^3 − x.

  > **Proposition 3.4.** For d a congruent number, the distinct locus U has infinitely many points with M = 0
  > over Q(i, √d).

  > **Proposition 3.6.** [Coordinate hyperplane sections Z' = Z_M ∪ Z_middle ∪ Z_corner:] All irreducible
  > components of Z' are smooth geometrically connected curves defined over Q(i, √2) whose degree and genera
  > are given by the following table: [#components 16 / 32 / 16; genus 1 / 5 / 17; degree 4 / 8 / 16].
  > In particular, Z' has 64 geometrically irreducible components in total.

  > **Proposition 4.11.** Up to automorphism, there are 14 magic octic K3 surfaces arising from magic squares
  > with 6 square entries. All of their associated discriminant double covers are branched over arrangements
  > of six lines in P^2. Except for Bremner's octic K3, which is smooth, all the rest have at worst ordinary
  > double points and their associated discriminant branch sextics contain triple points.

  > **Proposition 4.8.** The geometric Picard rank ρ(X̃_Q̄) = 19, where X̃_Q̄ is the resolution of X_Q̄.
  > [X = image of the six-square projection of orbit 7, the orbit containing the Bremner-Sallows square.]

  > **Proposition A.1.** The Fano scheme of lines F(V) of V, the variety of 3×3 magic squares of squares, is
  > empty.

  > **Remark A.2.** [...] V contains many conics. The 128 rational conics arising from the 3-distinct-entry
  > locus Z3 in Section 3.1 are all contained in the closed locus Z3 ⊂ V ∖ U. We leave open the question of
  > whether these are all the conics contained in V; we know there are finitely many by [12].

  Also: the introduction states "Bruin, Thomas, and Várilly-Alvarado [12] have shown Ṽ to be algebraically
  quasi-hyperbolic, i.e., it contains finitely many curves of genus 0 and 1." §4.1–4.2: 126 coordinate
  projections to P^4 give quartic del Pezzo surfaces (five-square squares), 23 orbits, 5 geometric
  isomorphism classes (Prop. 4.2); 126 magic cubic surfaces (Prop. 4.6); magic dodecic K3 surfaces twisted
  derived equivalent to the octic ones (Prop. 4.12); magic Enriques surfaces covered by Bremner's octic K3
  (Prop. 4.16).
- **On the seven-square example (verbatim, §4.3).** "This approach explains why the magic square with 7
  squares in (4) is so special. Indeed, it appears in the fiber of the rational point
  [373 : 289 : 565 : 425 : 205 : 527] of X, and it's purely a coincidence that E is a square in this fiber.
  Previous work of Bremner [11] also shows that squares of 7 squares arising from this orbit are rational
  points on high genus hyperelliptic curves on X, giving an alternate explanation."
- **Count discrepancy to note.** Bremner II lists 16 six-square configurations up to symmetry; Auel-Singer get
  14 octic K3 surfaces "up to automorphism" because orbits 7 ≅ 14 and 2 ≅ 13 are isomorphic (their proof of
  Prop. 4.11, citing Bremner II p. 296). Orbit numbering differs from Bremner's Roman numerals.
- **Relevance / reuse.** Genus-1 curves on X_9 exist (Prop. 3.3) — any classification must contain these 16.
  The six-square K3 equations, Picard ranks (Table 2, Prop. 4.8), and the elliptic fibration of orbit 7 are
  direct inputs for stages II–III; the projection X_9 → X_6 also factors through X_7 and X_8, so their
  divisors (exceptional curves, split hyperplane sections) push forward/pull back to the seven- and
  eight-square surfaces. Their 1204 divisor classes and Magma code are in Singer's repository [57]
  (not located yet; see Gaps).

### A.3 Bruin-Thomas-Várilly-Alvarado (BTVA), quasi-hyperbolicity via symmetric differentials

Placed in section A because it settles finiteness on X_9.

- **Citation.** Nils Bruin, Jordan Thomas, Anthony Várilly-Alvarado, *Explicit computation of symmetric
  differentials and its application to quasi-hyperbolicity*, Algebra & Number Theory 16 (2022), no. 6,
  1377–1405, doi:10.2140/ant.2022.16.1377; arXiv:1912.08908 (v1 18 Dec 2019, v3 12 Oct 2021; text read: v3).
  Ancillary code: https://arxiv.org/src/1912.08908/anc. Status: `written proof, independently refereed`.
- **Definition (verbatim, §1).** "In this article we call a complex projective surface Y algebraically
  quasi-hyperbolic if it contains only finitely many curves of geometric genus 0 or 1."
- **Statements (verbatim).**

  > **Theorem 1.4.** Let X be an irreducible complex projective surface whose singular locus S is a finite set
  > of isolated du Val singularities. Let τ : Y → X be a minimal resolution. Then for m ≥ 3, we have
  > h^0(Y, S^m Ω^1_Y) ≥ χ(Y, S^m Ω^1_Y) + Σ_{s∈S} χ^1(s, S^m Ω^1_Y). (1.1)
  > Moreover, the inequality h^0(Y, S^m Ω^1_Y) ≥ h^0(X, Ŝ^m Ω^1_X) − Σ_{s∈S} χ^0(s, S^m Ω^1_Y) (1.2) holds for
  > m ≥ 1.

  > **Theorem 1.5.** The complex projective surface X_ms ⊂ P^8 that parametrizes 3×3 magic squares of squares is
  > algebraically quasi-hyperbolic.
  > "In fact, using (1.1) we find that for m ≥ 47 there are global sections and that
  > H^0(Y_ms, S^47 Ω^1_Y_ms) ≥ 8448."

  > §1.4.2 / §7: "If X is a complete intersection of n − 2 quadrics in P^n with ℓ isolated A1 singularities, then
  > we use the lower bound (1.1) to show that the resolution Y has big cotangent bundle and is algebraically
  > quasi-hyperbolic for ℓ ≥ ℓ_min(n), where ℓ_min(n) is defined by
  > n: 6, 7, 8, 9, ≥10; ℓ_min(n): 73, 145, 217, 145, 0."

  > §7: "Unfortunately, X_ms is out of range of current computational techniques to explicitly determine
  > Ŝ^m Ω^1_{X_ms}, so we cannot apply the methods from Corollary 6.5 get an explicit description of the locus
  > of special curves."

  > **Proposition 6.2.** Suppose Y is as above and that ω ∈ H^0(Y, S^m Ω^1_Y). Then there are only finitely many
  > complete curves C on Y of genus at most 1 on which ω restricts to 0.

  > **Proposition 6.3.** Let Y be as above and suppose that ω1, ω2 ∈ H^0(Y, S^m Ω^1_Y). Then any complete genus 0
  > curve C ⊂ Y is contained in res(ω1, ω2).

  > **Proposition 6.4.** Let Y be as above and suppose H ⊂ Y is an effective divisor on Y. If
  > ω1, ω2 ∈ H^0(Y, S^m Ω^1_Y(−H)), then any complete genus 1 curve C on Y that intersects H is contained in
  > res(ω1, ω2).

  > **Corollary 6.5.** Let X ⊂ P^n be a complete intersection surface with a singular locus S = {s1,...,sℓ}
  > consisting of A1 singularities. Suppose that for a hyperplane section H_X of X we have
  > ω1, ω2 ∈ H^0(X, Ŝ^m Ω^1_X(−⌊m/2⌋H_X)). Then any genus 0 curve C on X (1) is contained in res(ω1, ω2), or
  > (2) is contained in one of the finitely many explicitly determinable hyperplanes, or (3) passes through at
  > least n + 1 distinct singularities, because C ∩ S spans P^n. Furthermore, any genus 1 curve C on X (4) is
  > contained in res(ω1, ω2), or (5) is contained in a linear subspace of dimension at most one more than the
  > span of C ∩ S. In particular, C passes through at least two singularities and if C ∩ S spans a linear
  > space of dimension at most n − 2, then the degree of C is at most the degree of X.

  > **Theorem 1.2 (perfect cuboid surface X_pc, 4 quadrics in P^6, 48 A1 points).** Any genus 0 curve on X_pc
  > must pass through at least six distinct singularities. Any genus 0 curve on X_pc other than van Luijk's
  > 32 plane conics must pass through at least seven singularities that span P^6. Any genus 1 curve on X_pc lies
  > in a linear space of at most one dimension higher than the linear space spanned by the singularities it
  > passes through. In particular, any genus 1 curve on X_pc passes through at least two singularities and is a
  > component of a hyperplane section or passes through at least six singularities spanning a hyperplane.

- **Relevance.** (i) Finiteness on X_9 is a theorem; the conditional theorem of section C needs only the
  arithmetic of those finitely many curves. (ii) The cuboid surface has the same numerical type as our
  seven-square surfaces (4 quadrics in P^6), so BTVA §7 (explicit sections of Ŝ^2Ω and Ŝ^4Ω twisted by
  hyperplane sections, resultant loci, Cor. 6.5) is the closest worked template for X_7.
- **Our observation (status: `written proof, unrefereed` — elementary counting by this track; to be
  re-verified by the geometry track):** nodes of X_k lie over the triple points of the
  arrangement all of whose three lines are branch lines, 2^(k−4) nodes over each (for k = 9 this gives 32,
  matching Carlson Lemma 2.2). In the index grid {−1,0,1}^2 the cells (±1,0), (0,±1) lie on 2 grid lines,
  (±1,±1) on 3, the centre on 4 (24 = 8·3 incidences). A seven-cell subset keeps at most 5 of the 8 grid lines
  (release two cells on 2 grid lines that share one, e.g. (1,0) and (−1,0) — two opposite corners of the
  displayed square), so X_7 has at most 5·8 = 40 nodes < ℓ_min(6) = 73; an eight-cell subset keeps at most
  6 grid lines, so X_8 has at most 6·16 = 96 nodes < ℓ_min(7) = 145. Exact node counts per configuration are
  in section B.1 (X_7: 16, 24, 32 or 40 nodes; X_8: 64, 80 or 96). Also c1^2 = 16 < c2 = 80 (n = 6) and
  c1^2 = 128 < c2 = 256 (n = 7), so Bogomolov's c1^2 > c2 criterion fails too, and so does Roulleau-Rousseau's
  (section B.3). **Neither BTVA's count nor the other published bigness criteria we checked give
  quasi-hyperbolicity of any seven- or eight-square surface;** whether those surfaces are algebraically
  quasi-hyperbolic is, as far as we found, open.

### A.4 Bremner, "On squares of squares" (Acta Arith. 88, 1999)

- **Citation.** Andrew Bremner, *On squares of squares*, Acta Arithmetica 88 (1999), no. 3, 289–297
  (received 3.8.1998, revised 16.11.1998), doi:10.4064/aa-88-3-289-297. Text read: journal scan at
  http://www.multimagie.com/Bremner1.pdf. Status: `written proof, independently refereed`.
- **Content (verbatim).** Two problems are distinguished: "The first, to find magic squares with as many as
  possible of the entries being perfect squares; and the second, to find squares with perfect square entries
  ('squared squares') in which as many as possible of the eight row, column, and diagonal sums are equal. In
  this note, we do not treat the first problem, other than to exhibit the magic square
  [373^2 289^2 565^2 / 360721 425^2 23^2 / 205^2 527^2 222121] which has seven square entries; it seems that an
  example with eight distinct square entries is unknown."
  Robertson's criterion as used there: "the existence of a magic square of squares is equivalent to the
  existence of three points in 2E(Q) with x-coordinates in arithmetic progression" for E: y^2 = x(x^2 − c^2).
  §2: the elliptic surface λ(λ^2 − 1)Y^2 = X(X^2 − 1) over Q(λ) (fibres I0* at λ = 0, ∞, ±1) has
  rank E(C(λ)) = 2, which yields families of squared squares with all sums equal except the non-principal
  diagonal, "squares of the following degrees up to 300 were found: 8, 16, 20, …".
  §3: "The only example found of a non-trivial magic square with entries in an odd-degree extension of Q"
  — a square of squares over a field of degree 27. "The smallest degree extension of Q in which we know an
  example of a magic square of squares has degree 4" (over Q(√3, √133)), and a family over Q(i, √(μ^3 − μ)).
- **Relevance.** Origin of the seven-square example; the near-miss (seven equal sums) families; first
  magic squares of squares over number fields.

### A.5 Bremner, "On squares of squares II" (Acta Arith. 99, 2001)

- **Citation.** Andrew Bremner, *On squares of squares II*, Acta Arithmetica 99 (2001), no. 3, 289–308
  (received 1.6.2000, revised 18.8.2000), doi:10.4064/aa99-3-6. Text read: journal scan at
  http://www.multimagie.com/Bremner2.pdf. Status: `written proof, independently refereed` (parametrisations
  "available to interested parties from the author", not printed).
- **Main claims (verbatim).**
  - §0: "there apparently is known just one non-trivial magic square (together with its symmetries) with seven
    square entries [the example] and no examples known of non-trivial squares with eight square entries,
    unless one extends the ground field".
  - §0: "By studying this surface in each of the sixteen ways (up to symmetry) of selecting six entries from a
    3 × 3 square, we show that for each of these sixteen configurations there are infinitely many magic squares
    with the six entries being perfect squares. This is done by parametrizations in one variable, so that
    asking for a seventh entry to be square in these examples involves finding rational points on
    hyperelliptic curves (in general of high genus) of type f(t) = □. But we have been unable to find any
    magic squares with seven square entries, other than the example at (1)."
  - §1: "Duncan Buell [5] has shown by careful search that there is no seven-square magic square
    corresponding to the 'hour-glass' configuration in which the central element of the square is less than
    25 · 10^24."
  - §2: "We find in this manner parametrizations for the squares in Categories I–XVI of respective degrees 12,
    8, 12, 20, 12, 12, 12, 20, 20, 12, 20, 20, 8, 12, 20, 12 (but do not claim in any particular Category to
    have found the parametrization of smallest degree)."
  - §2 (Category VII): "In order to try and find a seven-square magic square, (12) was searched for solutions
    also satisfying at least one of the equations (13). The only solution (up to symmetry) occurred at λ = 13
    with (p, q) = (9, 2), giving rise to the square at (1). [...] the search covered the region
    p + q + n(λ) + d(λ) ≤ 1000."
  - §2 Remark (Category II, degree-8 family): m22 square reduces to an elliptic curve "of conductor 48 [that]
    has rank 0, forcing μ = 0"; m11 or m33 square reduces to a genus-3 curve whose points are not determined.
  - §3 (Category III, the smooth K3 S: T^2+U^2 = V^2+W^2 = X^2+Y^2, TU+VW+XY = 0): symmetry group of order
    384; 24 + 8 conics and 32 lines; elliptic fibration E_λ with Lemma "E_λ(C(λ)) ≃ Z × Z × Z/4Z × Z/2Z";
    "**Theorem.** The following 20 divisors generate NS(S, C) over Z [...]"; "**Corollary.** Any rational curve
    on S has even degree."; rational curves on S up to degree 14 enumerated (none of degree 4, 8, 12; one
    sextic and one decic up to symmetry; six of degree 14), with "A search for values of λ making one of these
    latter three entries square disclosed only λ = ±1, giving trivial cases."
  - §4: an infinite family of eight-square magic squares over Q(√3) from the rank-1 curve
    Y^2 = X(X^2 + 8X + 4); "None of the squares we computed had the ninth element m23 a perfect square in
    Q(√3)."
- **Relevance / reuse.** The 16 six-square K3 surfaces and their elliptic fibrations are the starting objects
  for the "release two cells" route; Bremner's method (Swinnerton-Dyer: Néron-Severi generators, involutions
  from elliptic pencils, enumeration of rational curves by degree via the quadratic form (25)) is exactly a
  classification of rational curves on X_6 for one configuration, up to degree 14. The Q(√3) eight-square
  family is the model for constructions over quadratic fields.

### A.6 MagicNumbers archive (labs.ofertiber.com)

- **Citation.** MagicNumbers (Ofer Tiber Labs), "What we know so far — MagicNumbers findings",
  https://labs.ofertiber.com/magic-square/research.html, with the machine-readable archive
  https://labs.ofertiber.com/magic-square/research-data.json (generatedAt 2026-10-04T06:29:14Z, source revision
  28f3de3f5c1c…, **213 documents**; the project brief's "209 reports" is an older count). Anonymous / no named
  human author. Status of every claim: the site's own wording: "Proofs marked 'proved here' were produced and
  reviewed with AI assistance and exact computer checks. None has yet been refereed by an independent human,
  and novelty is not established." So `written proof, unrefereed` for proofs and `computer algebra /
  numerics only` for searches.
- **What it establishes and how** — see `EXHAUSTED.md` for the full digest; headline claims verbatim:
  - Search: "No 3×3 magic square of nine distinct positive squares has a center root c ≤
    1,000,000,000,000,000, so a center entry up to 10^30." Scope: "A finite exclusion, not a proof. It trusts
    the reviewed filter theorems, the compiled programs, the GPU runtime and the certificate tools (PARI,
    SymPy, Z3). For the step from 10^14 to 10^15, the review of the engine's source was by an AI, not a
    human." (Validation record 2026-10-04.)
  - Seven squares: "A scan of every square center with root up to 10^8 found one magic square with at least
    seven square entries and nine distinct entries: Bremner's (magic sum 541,875), up to symmetry and scaling.
    With a non-square center, where seven squares need at least three full opposite pairs, there is none up
    to 5 × 10^10." (Near-miss curve phase, 28 Sep 2026; non-square entries allowed to be negative.)
  - Six-square families: "The 233 six-square boards with three full pairs (centers up to 10^9) led straight
    to a classical structure. Most of them are pairs of points on congruent-number curves y² = x³ − n²x, and 19
    lines through the data are whole infinite families of such boards. Along each family a seventh square is a
    genus-5 condition, so each family carries only finitely many seven-square boards. 380,000 group-law
    points, with entries up to about 47,000 digits, gave none beyond degenerate ones."
  - "The seventh squares give 57 explicit genus-5 curves. Their Jacobians have rank at least 6, above the
    genus, so the standard Chabauty method does not apply. A first elliptic-Chabauty attempt on the smallest
    curve needed rank at most 3 over a quartic field; for the class of its known point, the provable bounds
    (Magma, under GRH) were 6 to 10."
  - Conics: "The surface of all magic squares of squares contains no lines and exactly 128 conics. All 128 lie
    on the two known boundary families, where every magic square has at most three distinct entries" (record
    `conic-classification-20260912`, elementary proof via binary forms; "Two AI models from different vendors
    re-derived the classification blind and checked the proof; no human has reviewed it").
  - Centre divisor: "Center-divisor theorem. M is not identically zero. At every geometric source point x, its
    vanishing multiplicity satisfies ord_x(M) <= floor(d/2)." for any nonconstant f: P^1 → V of degree d
    (record `center-divisor-assessment-20260912`).
  - Low-genus classification: "NO-GO for launching a complete curve-classification computation now. No
    unconditional numerical degree bound, complete divisor-class search space, or explicit differential
    certificate was obtained." It records the conditional bound: two sections of Sym^m Ω_Y ⊗ O_Y(−H) with
    non-zero resultant R would force every non-exceptional curve of genus ≤ 1 into div(R), and
    "degree(C) <= 64(3m²-2m)" (record `low-genus-feasibility-20260912`).
  - Seven-square model through Bremner's example: "any nonconstant rational formula through P must have even
    root degree at least four" (record NONLINEAR_SEVEN_SQUARE_RESEARCH, 8 Sep 2026; for the specific
    positional pattern of the known example, roots as homogeneous polynomials in two parameters).
  - Limitations proved: finite Brauer sets never obstruct ("every finite collection of Brauer classes has
    consistent local solutions, even with positive roots"); descent leaves infinitely many locally soluble
    twists; Hill's claimed nonexistence proof (arXiv:2510.08286v3) has a gap.
- **Relevance.** Defines what *not* to repeat (six-square families + point search on the seventh-cell curves;
  bounded searches; local/Brauer/descent obstructions). Positive leads it leaves: the 57 explicit genus-5
  curves (Jacobians isogenous to products of five elliptic curves) and the 19 congruent-number fibres on
  six-square K3 surfaces.

### A.7 Boyer: multimagie.com, the Mathematical Intelligencer article, and the prize

- **Citations.** C. Boyer, *Some notes on the magic squares of squares problem*, Math. Intelligencer 27
  (2005), no. 2, 52–64, doi:10.1007/BF02985794 (paywalled; only the beginning is on multimagie.com; full text
  not obtained — see Gaps). Web pages (read 2026-12-03): "Magic squares of squares"
  http://www.multimagie.com/English/SquaresOfSquares.htm; "Latest research on the 3x3 magic square of squares
  problem" http://www.multimagie.com/English/SquaresOfSquaresSearch.htm (HTTP Last-Modified 2020-06-04);
  "Enigmas" http://www.multimagie.com/English/Enigmas.htm (Last-Modified 2020-06-02); "Unsolved multimagic
  problems" http://www.multimagie.com/English/Problems.htm.
- **Enigma 1, exact wording (Enigmas page).** "Who can construct, or prove the impossibility: 3x3 magic square
  using 7 (or why not 8, or 9) distinct squared integers different from this only known example (and of its
  rotations, symmetries and k² multiples): [373² 289² 565² / 360721 425² 23² / 205² 527² 222121]".
- **Open problem 2 (Problems page) = Enigma 1.** "I here offer a €100 prize + a bottle of champagne to the first
  who will solve an 'easier' problem: provide a new example of a 3x3 magic square with seven distinct square
  entries, different than (AB1) and its rotations, symmetries, or k² multiples. Or provide any example with
  eight square entries. (Equivalent to Enigma 1)". (The €100 on this page is the 2005 amount; see next item.)
- **Prize status (verbatim, Latest-research page).** "The two corresponding prizes are still to be won!
  $100 prize offered by Martin Gardner since 1996, on problem 1; €1,000 prize + a bottle of champagne since
  2010 (was only €100 from 2005 to 2009), on my 'easier' sub-problem 2 = enigma 1".
  Enigmas page table: "Main enigma #1 (€1000)*". And: "Important remark on the main enigma #1. Strictly
  speaking, an impossibility proof of 8 or 9 distinct squared integers in a 3x3 magic square is not a solution,
  because another 3x3 magic square using 7 squared integers remains (perhaps) possible. However, because such
  an impossibility proof would be an impressive result, it will be rewarded by a prize: €500 + bottle of
  champagne."
- **What counts as a solution (our reading of the wording, not Boyer's):** seven *distinct* entries that are
  squares of integers in a 3×3 magic square whose nine entries are distinct (the page's open problem 2
  says "seven distinct square entries"; the "magic square" convention of the site is distinct entries);
  equivalence is up to rotations, reflections and multiplication by k². The page does not say whether
  non-square entries may be negative or zero; the known example has all entries positive. Treat
  positivity of all nine entries as required to be safe.
- **Currency of the status.** The site was last modified in June 2020; its last search-log entry is dated
  "Received May 18, 2020". No newer statement from the sponsor was found. The project brief's "Prize Problem Ledger"
  was not located (see Gaps). MagicNumbers (research page, further-reading list) also mentions
  "Numberphile, 'A Magic Square Breakthrough' (2025) … and the announcement of Matt Parker's US$10,000 prize"
  — not verified at the primary source yet (Gaps).
- **Search history recorded on the Latest-research page (selected, verbatim).** "Randall Rathbun made a
  serious attempt to solve the enigma #1 [...] He created more than 116,000,000 magic squares having 6 squared
  entries, looking to see if their 7th, 8th or 9th entries was a squared integer. But alas, no new solution!"
  (March 2010). "Randall Rathbun, USA, found the elliptic curve of rank 4 y2 = x3 - x2 + 7528505392x +
  671534074163712 giving the only previously known example with 7 squared entries. [...] thousands of points on
  this curve (producing numbers with thousands of digits!) did not produce any other magic square with 7 squared
  entries..." (March 2017). Sallows' Gaussian-integer seven-square example (April 2010; see section D).

### A.8 Chaffin's exhaustive seven-square search

- **Citation.** Ben Chaffin, "Searching for a magic square of (mostly) squares", web page dated Nov 17, 2019
  (work "mostly done more than 10 years ago, around 2008"), https://benchaffin.com/magic-squares/magic-squares.html.
  Status: `computer algebra / numerics only` (no code or certificates published).
- **Claim (verbatim).** "There are no more magic squares which use 7 or more squares which have a non-square
  central cell up to 10^14, or a square central cell up to 10^28. The search considered over 3 trillion values
  for E, and checked about 875 trillion magic squares." Scope: Boyer's seven-cell configurations 7.I–7.VIII
  (7.I–7.VI with square centre, 7.VII–7.VIII with non-square centre); pairs sharing a common factor with E
  are skipped; the absolute value is tested ("the negative of a square is not exactly what I'm looking for,
  but it's still interesting").

### A.9 Smaller classical sources

- **Robertson.** J. P. Robertson, *Magic squares of squares*, Math. Magazine 69 (1996), no. 4, 289–293,
  doi:10.1080/0025570X.1996.11996457. **Primary text not obtained** (publisher paywall). Content known only
  through Bremner I, quoted above: a magic square of squares exists iff three points of 2E(Q) on
  E: y^2 = x(x^2 − c^2) have x-coordinates in arithmetic progression. Status `written proof, independently
  refereed`.
- **Rabern.** L. W. Rabern, *Properties of magic squares of squares*, manuscript dated July 2002
  (https://landon.github.io/graphdata/Papers/magic.pdf; published version reportedly Rose-Hulman Undergrad.
  Math. J. 4 (2003), no. 1, not checked). Verbatim: "Theorem 1.1 All entries of the magic square must be
  odd." [for a primitive solution]; "Theorem 1.2 The only prime divisors of e are of the form p ≡ 1(mod 4)."
  [e = centre root]; "Corollary 1.1 No prime p ≡ 3(mod 8) divides any entry."; "Theorem 1.4 No prime
  p ≡ 5(mod 8) divides a middle-side entry." Status `written proof, unrefereed` (manuscript version read).
  Relevance: constraints for nine-square solutions only.
- **Sallows.** L. Sallows, *The lost theorem*, Math. Intelligencer 19 (1997), no. 4, 51–54 (copy at
  http://www.multimagie.com/Sallows.pdf). Its "Theorem. To every parallelogram drawn on the plane there
  corresponds a unique equivalence [class of 3×3 magic squares]…" (a geometric description of 3×3 magic
  squares); source of the near miss LS1 [127² 46² 58² / 2² 113² 94² / 74² 82² 97²] (seven of eight sums
  21609). Status `written proof, independently refereed` (expository).
- **Pierrat-Thiriet-Zimmermann.** P. Pierrat, F. Thiriet, P. Zimmermann, *Magic squares of squares*,
  note dated March 13, 2015, https://members.loria.fr/PZimmermann/papers/squares.pdf. "Lemma 1. For any
  magic 3 × 3 square of squares which is primitive, the corresponding sum must be s = 3 mod 72, and the
  (square) elements must be 1 mod 24." and "for all problems 7.I to 7.VIII from [1] we got the same
  constraint: all square elements must be 1 mod 24." They point out that Buell's hourglass search assumes
  coprime lines ("which does not necessarily hold") and give hourglass near-solutions modulo 2^47 and 2^57.
  Status `written proof, unrefereed` / numerics. Relevance: congruence conditions on seven-square boards.
- **Buell.** D. A. Buell, *A search for a magic hourglass*, preprint (1999, posted 2004),
  http://www.multimagie.com/Buell.pdf — downloaded but its text layer is unreadable; claim known through
  Bremner II and PTZ (centre < 25·10^24). Primary not read.
- **Boyer 2004 search note.** C. Boyer, *A search for 3x3 magic squares having more than six square integers
  among their nine distinct integers*, draft v2, 16 Sep 2004, http://www.multimagie.com/Search.pdf — defines
  the eight seven-square configurations 7.I–7.VIII used by Chaffin and PTZ (figure not machine-readable).
- **Hill.** O. Hill, *On arithmetic progressions and a proof of the nonexistence of magic squares of squares*,
  arXiv:2510.08286v3 [math.GM], 7 Apr 2026. Claims nonexistence. MN's audit says the decisive step compares
  coefficients of an equation valid at one point. We did not re-audit it; nobody else in the literature we
  saw accepts the claim. Treat as `written proof, unrefereed`, disputed.

### A.10 Recent AI-assisted working records (2026), relevant to the curve census

None of these is refereed; all are written largely by AI agents. They matter because they contain the most
recent claims on genus 1 and on families, and the project must not redo them blindly.

- **Carlson's repository** https://github.com/drew2apps/magic-square-of-squares-lean (Apache-2.0; tags v0.3.3
  … v0.8.3; last push 2026-12-03; commit 0f3cc52 "Release 0.8.3"). Folder `experiments/genus1_bound/` ("Tier D,
  not counted … nothing here has been read by a person") states, among "statements safe at tier D" after an
  AI review (verbatim excerpts):
  - "G1-Z. F = Π_P (z_{i_P} + √−1 z_{k_P}) / z₀₀⁸ (product over the 8 progressions) has even divisor on the
    smooth locus of V, and the normalisation Z of V in ℂ(V)(√F) is a smooth double cover branched exactly at
    the 256 nodes; K_Z² = 1152, c₂(Z) = 768, χ(O_Z) = 160, K_Z ample." (Note K_Z^2 > c2(Z): Bogomolov applies
    on Z.)
  - "G1-B, given Miyaoka's Remark G (Publ. RIMS 44 (2008), p. 408, as extracted by page readers; no person has
    read it): every irreducible curve of geometric genus 1 on Ṽ lies over a plane curve of degree d ≤ 152".
  - "G1-Q5: … So no curve of geometric genus 1 on Ṽ lies over a plane quintic — Magma externally trusted".
  - "The 16 centre curves: V ∩ {z₀₀ = 0} is the union of 16 smooth curves of genus 1, each defined over ℚ(i)
    and not over ℚ, forming 8 pairs of complex conjugates; none has a real point; each is isomorphic over ℚ(i)
    to C0: w² = u² + v², z² = u² − v², which is isomorphic over ℚ to E: y² = x³ − x; E(ℚ(i)) ≅ ℤ/2 × ℤ/4 …
    Each curve has exactly 8 ℚ(i)-points; together they are the 64 nodes over (0:1:0) and (0:0:1)".
  - Not safe per their own review: anything about genus-1 curves of degree 6 ≤ d ≤ 152 ("not classified"), or
    "that the 16 are the only ones (that hypothesis, H16, is open)".
  Reference for Miyaoka: Y. Miyaoka, *The orbibundle Miyaoka-Yau-Sakai inequality and an effective
  Bogomolov-McQuillan theorem*, Publ. RIMS 44 (2008), 403–417 — **read in full; see `MIYAOKA.md`**: Remark G
  (p. 408) reads as quoted, the use of it is legitimate, and our independent recomputation reproduces
  d ≤ 152 and the table D(S1).
- **Kepler71** https://github.com/Kepler71/magic-square-of-squares (created 2026-09-12, last push 2026-09-26;
  "working record of a two-day computational study … The problem is not solved here."). Claims (proved (SW)):
  exclusion of three edge-pair ratio families at every scale via genus-2 curves, Weil restriction and elliptic
  Chabauty; an open Cassels-Tate pairing implementation over quadratic fields; a "slope" census (s ≤ 500)
  closing 76,000 slopes by rank-0 Jacobian factors; geometric remarks (in Russian, unrefereed): "V —
  (ℤ/2)⁴-накрытие 4-узловой дель Пеццо D ⊂ P⁴ … с ветвлением по четырём кривым рода 5", "восемь расслоений
  V → P¹ рода 49 через тройные точки", "H^{2,0}(V) = 84 K3-куска (по 1) ⊕ 9 кусков Хорикавы (по 3) = 111".
  Has a file `SEVEN_LINES_GLOBAL_TARGET_2026-09-25_FROM_CODEX.md` (about seven *lines*, i.e. sums; not read).
- **uwe-schwarz** https://github.com/uwe-schwarz/magic-squares-of-squares — AI-generated archive on centre
  prime support (cited by MN; not read by us).
- **dzoba** https://github.com/dzoba/magic-squares-of-squares — appeared in a web search as an AI-agent
  working record trying "to make the finiteness of genus-0 and genus-1 curves explicit" ("exactly 4 of the 37
  elliptic quotients of the genus-5 pencil have generic rank 0" per the search snippet); **the repository
  returns 404 on 2026-12-03**, so nothing could be verified.
- **Michaud-Rodgers** (Warwick student talk, 26 Feb 2019,
  https://warwick.ac.uk/fac/sci/maths/people/staff/michaud/magisquarestalk.pdf): "The magic hourglass variety
  contains no lines"; "we find a whole class of degree 8 curves lying on the variety. Unfortunately, none of
  these curves go through any rational points", e.g. c = a + b, g = α(a − b), h = α(2a + b), i = α(a + 2b),
  (1/3)(2a² − 4ab − b²) = f², (2/3)(a² + ab + b²) = e², (2/3)(a² + 4ab + b²) = d², α = 1/√−3 (our transcription of the slide's text layer; fractions uncertain,
  re-read the slide before use). (Slides; no proofs.) Relevant to the observer's conics 4(a² ± ab + b²) = 3m² in the project brief.

---

## B. Methods that transfer

### B.1 Hirzebruch's Kummer covers of the plane branched along line arrangements

- **Primary:** F. Hirzebruch, *Arrangements of lines and algebraic surfaces*, in Arithmetic and Geometry,
  vol. II, Progr. Math. 36, Birkhäuser, Boston, 1983, 113–140. **Primary text not obtained** (not freely
  available). Formula used below is as quoted by A. Suciu, *Fundamental groups of line arrangements:
  enumerative aspects*, arXiv:math/0010105v2, Theorem 6.3 (secondary), and checked numerically.
- **Statement (Suciu's quotation, verbatim).** For an arrangement A of n lines that is not a pencil, with
  s = |L_2(A)| intersection points, m_r points of multiplicity r, b_2 = Σ_r m_r (r − 1):
  "Theorem 6.3 (Hirzebruch [37]). The Chern numbers of M_N(A) are given by
  c1^2 = ((3b2 − s − 5n + 9)N^2 − 4(b2 − n)N + (b2 + n + m2)) N^(n−3),
  c2 = ((b2 − 2n + 3)N^2 − 2(b2 − n)N + (b2 + s − m2)) N^(n−3)."
  "if B is the braid arrangement, with n = 6, s = 7, m2 = 3, and b2 = 11, then M2(B) has c1^2 = 0 and c2 = 24
  (in fact, as noted by Hirzebruch, M2(B) is the Kummer surface)."
- **Our check** (`literature/hirzebruch_check.py`, exact rational arithmetic, < 0.1 s; status
  `computer algebra / numerics only`): with N = 2 the formula reproduces Suciu's braid example and, for the
  full grid arrangement (n = 9, s = 20, m2 = 12, m3 = 8, b2 = 28), gives c1^2 = 576 and c2 = 768 — exactly
  Auel-Singer's Theorem 2, computed there by a different route. For every sub-arrangement it agrees with the
  complete-intersection formulas c1^2 = (k−6)^2 2^(k−3), c2 = ((k−1)^2 − 7(k−1) + 16) 2^(k−4). It also
  enumerates the D4-orbits of chosen cells (16, 8, 3, 1 for k = 6, 7, 8, 9 — the counts in the project brief) and
  the triple points kept by each, hence the node counts 2^(k−4)·m3:

  | k | released cells (index (i,j), D4-orbit representative) | triple points | double points | nodes |
  |---|---|---|---|---|
  | 7 | (1,0),(1,1) | 4 | 9 | 32 |
  | 7 | (1,−1),(1,1) | 3 | 12 | 24 |
  | 7 | (0,1),(1,0) | 4 | 9 | 32 |
  | 7 | (0,1),(1,−1) | 3 | 12 | 24 |
  | 7 | (0,0),(1,1) | 2 | 15 | 16 |
  | 7 | (0,0),(1,0) | 3 | 12 | 24 |
  | 7 | (0,−1),(0,1) | 5 | 6 | 40 |
  | 7 | (−1,1),(1,−1) | 3 | 12 | 24 |
  | 8 | (1,1) | 5 | 13 | 80 |
  | 8 | (1,0) | 6 | 10 | 96 |
  | 8 | (0,0) | 4 | 16 | 64 |
  | 9 | — | 8 | 12 | 256 |

  (Cell (i,j) is the entry m + iS + jD. All X_7 have K^2 = 16, c2 = 80; all X_8 have K^2 = 128, c2 = 256.)
- **Reuse.** Chern numbers, and through Hirzebruch's school (Barthel-Hirzebruch-Höfer, *Geradenkonfigurationen
  und algebraische Flächen*, Vieweg 1987 — not obtained) the explicit description of curves over the
  arrangement points. For N = 2 Hirzebruch's M_2 has the same Chern numbers as the minimal resolution, so
  no (−1)-curves arise.

### B.2 Abelian covers (Pardini)

- **Primary:** R. Pardini, *Abelian covers of algebraic varieties*, J. reine angew. Math. 417 (1991),
  191–213, doi:10.1515/crll.1991.417.191. **Primary text not obtained** (paywall). Known content (from the
  citing literature, not verified verbatim): normal abelian covers are determined by "building data", line
  bundles L_χ indexed by characters and branch divisors D_H indexed by cyclic subgroups with fixed generator,
  subject to linear relations; formulas for the invariants. Relevance: the (Z/2)^(k−1) covers X_k and all
  their intermediate quotients (sub-covers by subgroups of the covering group) are abelian covers with
  explicit building data; the K3, elliptic and rational intermediate quotients of X_7 asked for in the
  project brief are computed this way. Carlson §3.1 uses the same character decomposition (even subsets T of the
  cells).

### B.3 Bogomolov's theorem; nodal surfaces with big cotangent bundle

- **Bogomolov** (as exposed by M. Deschamps, *Courbes de genre géométrique borné sur une surface de type
  général [d'après F. A. Bogomolov]*, Séminaire Bourbaki 1977/78, exp. 519, LNM 710, Springer 1979, 233–247;
  read at https://www.numdam.org/item/SB_1977-1978__20__233_0.pdf; the scan's text layer is partly garbled,
  wording below reconstructed from it). "0.4. Théorème.- Soit X une surface propre et lisse de type général
  minimale. (i) Si c1^2 > c2, les courbes de genre géométrique borné tracées sur X forment une famille
  limitée." "3.4.5. Corollaire.- Soit X une surface de type général telle que c1^2 > c2. Il n'existe sur X
  qu'un nombre fini de courbes de genre géométrique 0 ou 1." Status `written proof, independently refereed`.
  **Not applicable to X_7, X_8, X_9:** K^2 = 16 < 80, 128 < 256, 576 < 768.
- **Bogomolov-De Oliveira** (*Hyperbolicity of nodal hypersurfaces*, J. reine angew. Math. 596 (2006)) —
  primary not obtained. BTVA Remark 4.3 (verbatim): "It has been previously noted (see [RR14, Remark 12])
  that [BDO06, Lemma 2.2] is flawed." Do not use BDO06's thresholds.
- **Roulleau-Rousseau.** X. Roulleau, E. Rousseau, *Canonical surfaces with big cotangent bundle*, Duke Math.
  J. 163 (2014), no. 7, 1337–1351, arXiv:1303.3377. "Theorem 1. Let X be a canonical surface, Y → X its
  minimal resolution and 𝒳 → X the orbifold associated to X. If s2(Y) + s2(𝒳) > 0, then the cotangent bundle
  of Y is big. In particular, Y has only finitely many rational or elliptic curves." Here s2 = c1^2 − c2 and,
  by their Prop. 7, c2(𝒳) = c2(Y) − Σ(n+1)a_n + Σ a_n/(n+1) + … (for A1 points: c2(𝒳) = c2(Y) − (3/2)ℓ).
  **Our evaluation** (elementary; `written proof, unrefereed`): s2(Y) + s2(𝒳) = 2(K^2 − c2) + (3/2)ℓ equals
  −68, −80, −92, −104 for X_7 with ℓ = 40, 32, 24, 16; between −112 and −160 for X_8; and **exactly 0** for
  X_9 (2(576 − 768) + 384). So Roulleau-Rousseau's criterion fails on all of them, X_9 by the boundary case;
  this is consistent with BTVA §1.4.1's remark that RR's orbifold method is weaker than BTVA's (1.1).
- **Newer bigness criteria checked (abstracts only):** Brotbek-de Oliveira-Rousseau, *Surfaces of general
  type with extremal cotangent dimension*, arXiv:2609.18798 (Horikawa surfaces, low slope); W.-Y. Xu,
  *Symmetric differentials on weighted hypersurfaces*, arXiv:2609.27625; Bruin-Ilten-Xu, *Local Euler
  characteristics of A_n-singularities and their application to hyperbolicity*, Épijournal Géom. Algébrique 9
  (2025), arXiv:2312.01722 (extends BTVA's local computation to A_n; for A1 nodes BTVA's χ^0, χ^1 are already
  exact). None treats our surfaces.

### B.4 Explicit symmetric differentials: Vojta, García-Fritz, García-Fritz-Urzúa (Büchi-type surfaces)

- **Vojta.** P. Vojta, *Diagonal quadratic forms and Hilbert's tenth problem*, in Hilbert's Tenth Problem:
  Relations with Arithmetic and Algebraic Geometry (Ghent, 1999), Contemp. Math. 270, AMS 2000, 261–274,
  doi:10.1090/conm/270/04378. **Primary text not obtained** (AMS paywall; the AMS site also serves a bot
  challenge to scripted and headless-browser access). Statement as quoted verbatim in N. C. García Fritz, *Curves
  of low genus on surfaces and applications to Diophantine problems*, PhD thesis, Queen's University, August
  2015, http://hdl.handle.net/1974/13545 (secondary; read): the Büchi surface is
  B_n: 2x0^2 = x_{i}^2 − 2x_{i+1}^2 + x_{i+2}^2 (i = 1, …, n − 2) in P^n, and "Theorem 2.9 (Vojta). For n ≥ 8,
  the only curves of genus 0 or 1 on B_n are the 2^n lines ±x1 = ±x2 − x0 = . . . = ±xn − (n − 1)x0." The thesis
  continues: "Under the Bombieri-Lang conjecture for the surface B_n, we thus obtain that all but finitely many
  rational points on B_n lie on these curves." The k-th power version, thesis Theorem 5.2 (= García-Fritz,
  *Sequences of powers with second differences equal to two and hyperbolicity*, Trans. AMS 370 (2018),
  3441–3466; journal version not read): "(a) For k > 2 and n ≥ 8, there are no curves of genus 0 or 1 on
  X_{n,k}. (b) For k ≥ 6 and n ≥ 4, there are no curves of genus 0 or 1 on X_{n,k}." Thesis Theorem 1.5: "For
  n ≥ 11, the only curves of genus 0 or 1 on X_n are the trivial" [lines].
- **García-Fritz.** N. García-Fritz, *Quadratic sequences of powers and Mohanty's conjecture*, Int. J. Number
  Theory 14 (2018), no. 2, 479–507, arXiv:1610.05340. Verbatim: "Theorem 5. • If k ≥ 3 and n > 5/(k−1) + 5,
  then there are no curves of genus 0 or 1 on X_{n,k}. • If k = 2 and n ≥ 11, then the only curves of genus
  0 or 1 on X_{n,k} are the lines [s + t : ±(2s + t) : · · · : ±(ns + t)] with [s : t] ∈ P^1." and the
  conditional corollary "Theorem 8. Assume the Bombieri-Lang conjecture for Q-rational points on the surface
  X_{11,2}. Then there are (up to scaling) finitely many sequences of 11 rational numbers whose squares have
  constant second differences, but which are not in arithmetic progression (up to sign). Moreover, there
  exists an M > 0 such that if x1, ..., xM is a sequence of rational squares having constant second
  differences, then the sequence is trivial." Status `written proof, independently refereed`.
  **Structural comparison (ours):** X_{n,2} is the (Z/2)^(n−1)-cover of the plane of quadratics
  (a:b:c) branched along the n lines a i^2 + b i + c = 0, which are tangent to the conic b^2 = 4ac; tangent
  lines to a conic have no triple points, so those covers are smooth. Our grid arrangement has 8 triple
  points; its dual points (the 3×3 grid) lie on a pencil of cubics rather than on a conic — this is exactly
  the structure Carlson's first integral exploits (§1.4 (4): "the dual of a non-linear integral curve lies in
  a cubic of the pencil through the nine points dual to the cell lines").
- **García-Fritz-Urzúa.** N. García-Fritz, G. Urzúa, *Families of explicit quasi-hyperbolic and hyperbolic
  surfaces*, Math. Z. 296 (2020), 573–593, doi:10.1007/s00209-019-02439-x, arXiv:1804.07671 (v1 read).
  Verbatim: "Theorem 1.2. Let S be the surface of cuboids. Let S′ → S be its minimal resolution, and let E be
  the sum of the 48 exceptional curves. We have: (a) Every curve of geometric genus 0 or 1 must contain at
  least 2 of the 48 singularities of S. (b) If C ⊂ S is a curve which is smooth at the singular points of S,
  then deg(C) ≤ 4g(C) + 44. (c) If C ⊂ S′ is a rational curve which is neither exceptional nor contained in
  x0 x1 x2 x3 = 0, then C · E ≥ 8." "Theorem 1.4. Assume we have the relations m_i M_i = Σ_j a_{i,j} D_{i,j} in
  Pic(X), for some line bundles M_i, with 0 < a_{i,j} < m_i and gcd(a_{i,j}, m_i) = 1 for all i, j. Assume that
  the divisor Σ_i Σ_j D_{i,j} has simple normal crossings with D_{i,j} ω-integral curves. Then a tower of n cyclic
  covers of degree m_i X_n → X_{n−1} → ... → X_1 → X_0 := X is defined, where all X_k are normal projective
  surfaces with only cyclic quotient singularities. If Σ_i (1/m_i) Σ_j D_{i,j} − L is Q-ample, and
  a_{i,j} ≢ −a_{i,j′} (mod m_i) for all i, j ≠ j′, then X_n can have curves of geometric genus ≤ 1 only in the set
  of preimages of ω-integral curves in X." Definition 2.1 (ω-integral): "The curve C is said to be ω-integral
  if φ_C^* ω ∈ H^0(C̃, φ_C^* L ⊗ S^r Ω^1_C̃) is zero."
  **Applicability (ours):** for double covers m_i = 2 and a = 1, so a ≡ −a (mod 2) and the hypothesis
  "a_{i,j} ≢ −a_{i,j′}" fails, and our branch divisor is not simple normal crossings at the triple points;
  hence Theorem 1.4 does not apply directly (this is why their cuboid result, Theorem 1.2, is weaker than
  their m > 2 results). The ω-integral-curve framework itself is exactly Carlson's.
- **Pasten** (Büchi problem via ABC; function-field analogues): primary texts not read in this pass;
  García-Fritz notes "it is not clear that his method can be adapted to the general case". Low relevance.

### B.5 Linear relations among x-coordinates of triples on an elliptic curve (Caro-García-Fritz)

- **Citation.** J. Caro, N. García-Fritz, *Linear x-coordinate relations of triples on elliptic curves*,
  J. Number Theory 271 (2025), 109–121; arXiv:2310.17592v1 (26 Oct 2023; only version; text read, formulas
  checked on the rendered page because the text layer garbles case (c)). Status `written proof, independently
  refereed`.
- **Setting.** E: y^2 = x^3 + Ax^2 + Bx + C over C, e_E its origin, (c1, c2, c3) non-zero; X_{c1,c2,c3} ⊂ E^3 is the
  preimage under x × x × x: E^3 → (P^1)^3 of the closure of c1x1 + c2x2 + c3x3 = 0 ("a projective surface, and
  F|X : X → (P^1)^3 is a surjective, flat, and finite morphism of degree 8", Lemma 2.1). (As printed; the target must be read as the projective closure of the linear relation, a surface: a map from a surface cannot be surjective onto (P^1)^3. The definition and Theorem 1.2 use the surface target. Noted by the referee of [`reviews/prior-two-axis`](../reviews/prior-two-axis/REPORT.md).)
- **Theorem 1.2 (verbatim).** "Let E be an elliptic curve defined over C and let (c1, c2, c3) be a triple of
  non-zero complex numbers. Then, the images of all the non-constant morphisms Φ: E → X_{c1,c2,c3} ⊂ E^3 are
  classified into the following cases:
  (a) {(P, e_E, e_E): P ∈ E}, and every coordinate permutation of this elliptic curve.
  (b) {(P, [u]P, R): P ∈ E} with R ∈ E and u a unit in End(E), satisfying respectively
      x(R) = −A(c1 + c2)/(3c3) and c1 + u^2 c2 = 0, and every coordinate permutation of this scenario,
  (c) {(P, [u]P, [v]P): P ∈ E} where u, v are units in End(E) satisfying c1 + c2/u^2 + c3/v^2 = 0, and
  (d) {([√−2]P, ±P, ±P + (a, 0)): P ∈ E}, whenever E: y^2 = x^3 + ax^2 − 3a^2x + a^3 for any non-zero a ∈ C^× and
      c1 = 2c2 = 2c3, and every coordinate permutation of this scenario.
  Here, we identify End(E) with a subring of C."
- **Theorem 1.3 (verbatim).** "There exists an absolute constant D such that for any elliptic curve E/C, triple
  (c1, c2, c3) of non-zero complex numbers, and any finite rank subgroup Γ of E^3(C) the following holds:
  #(X_{c1,c2,c3} \ Z_{c1,c2,c3})(C) ∩ Γ ≤ D^{rk(Γ)+1}." (Z = the "Kawamata locus", the union of the translates
  of positive-dimensional abelian subvarieties in X.)
- **Corollary 1.1 (verbatim).** "There exists an absolute constant D such that the following holds: Let E/C be a
  non-CM elliptic curve, and let (c1, c2, c3) be a triple of non-zero complex numbers such that no subsum of
  c1 + c2 + c3 is equal to zero. Let Γ be a subgroup of E(C) of finite rank r. The number of triples
  (P1, P2, P3) ∈ (Γ \ {e_E})^3 satisfying c1x(P1) + c2x(P2) + c3x(P3) = 0 is at most D^{r+1}."
- **Relevance.** For the magic-square progressions (x-coordinates of doubled points on y^2 = x^3 − n^2 x in
  arithmetic progression: c = (1, −2, 1), A = 0, CM by Z[i], units ±1, ±i, x([i]P) = −x(P)): case (b) with the
  free coordinate in the middle needs 1 + u^2(−2) = 0, impossible for a unit; with the free coordinate at an end,
  e.g. {(P, R, [u]P)}, it needs c1 + u^2c3 = 1 + u^2 = 0, so u = ±i, and x(R) = −A(c1 + c3)/(3c2) = 0: the
  progressions x, 0, −x (middle term 0, i.e. centre entry 0 — the degenerate centre-zero locus, matching
  Auel-Singer's genus-1 curves over M = 0); case (c) needs 1 − 2/u^2 + 1/v^2 = 0 with u^2, v^2 ∈ {±1}, only
  u^2 = v^2 = 1: the diagonals {(P, ±P, ±P)}, all three x-coordinates equal; case (d) needs c1 = 2c2 = 2c3, not
  our coefficients. So, by Theorem 1.2, every elliptic curve on the one-axis progression surface
  X_{1,−2,1} ⊂ E^3 for E: y^2 = x^3 − n^2x is degenerate: a coordinate fixed at the origin, a centre-zero
  progression, or a constant progression (our reading; `written proof, unrefereed`, to be checked by the
  `seven/marks` track, which also has to translate the "doubled points" condition into this setting —
  elliptic curves on the preimage under multiplication by 2 map to elliptic curves or points on X).

### B.6 Perfect cuboid surface: the closest numerical twin of X_7

The cuboid surface S̄ is a complete intersection of 4 quadrics in P^6 with 48 nodes (K^2 = 16, c2 = 80): the
same numerical type as every seven-square surface X_7 (16–40 nodes).
- **Stoll-Testa.** M. Stoll, D. Testa, *Curves on the surface of cuboids* (formerly *The surface
  parametrizing cuboids*), arXiv:1009.0388v3 [math.AG] (24 Sep 2026; "v3: Title changed, accepted version";
  journal not stated). Verbatim: "Theorem 1.1. Aut_Q̄(S) = Aut_Q̄(S̄) is an explicitly given group G of order
  1536." "Theorem 1.2. The geometric Picard group of S has maximal rank rank Pic S_Q̄ = dim H^{1,1}(S(C)) = 64.
  It is generated by an explicitly known set of curves on S̄ together with the exceptional divisors."
  "Theorem 7.1. (1) All conics on S̄ are contained in G. (2) The surface S̄ does not contain smooth rational
  curves of degree 4. (3) All curves of degree 4 and arithmetic genus 1 on S̄ are in G." "Theorem 7.3. There
  are no integral curves of degree 6 on S̄." "Question 7.5. Are all the curves of (geometric) genus at most 1
  on S contained in G?" "Lemma 7.7. (1) A rational curve C on S̄ that is not a conic must satisfy C · E ≥ 8.
  (2) A curve C of geometric genus 1 on S̄ must satisfy C · E ≥ 4." And: "None of these cases covers the
  surface S: Bogomolov's inequality fails for S since (K_S)^2 = 16 < 80 = c2(S)". Status: computer-assisted
  proofs (Magma), accepted for publication.
  **Consequence for us:** even for the much-studied cuboid surface, finiteness of curves of genus ≤ 1 is
  open as of September 2026; the seven-square surfaces have fewer nodes, so no off-the-shelf criterion can
  be expected. The **method** — explicit Picard lattice (maximal rank), enumeration of classes of small
  degree with C·K ≤ 6 and non-negative intersection with known curves, push-forward to a K3 quotient
  (their K̄_c) — transfers verbatim and is the realistic route for "all curves of low degree" on X_7.
  Full method digest, the cuboid surface as a Kummer cover of P^2 (7 lines, 6 triple points), and the
  Picard-rank formula ρ(X̃_7) = 78 − Σ_T (22 − ρ(X̃_6(T))) over the seven six-cell subsets: `STOLL-TESTA.md`.
- **van Luijk.** R. van Luijk, *On perfect cuboids*, Doctoraalscriptie, Universiteit Utrecht, June 2000,
  https://pub.math.leidenuniv.nl/~luijkrmvan/ps/cuboids.pdf. "Proposition 3.3.31 The surface Υ is of general
  type." "Proposition 3.4.7 For the surface Υ̃ we have c1(Υ̃)^2 = 16 and c2(Υ̃) = 80." Lists 8 conics in A = 0
  and families of elliptic curves in hyperplane sections. Status `written proof, unrefereed` (thesis).
- **Freitag-Salvati Manni** (*Parameterization of the box variety by theta functions*, Michigan Math. J. 65
  (2016)) — not read; per Stoll-Testa they bound unibranch rational curves on S̄ by degree 176 via a product
  of modular curves. A modular/Siegel description of X_7 analogous to this is a candidate exotic route.
- **Enriquez-Jarossay-Saettone-Svoray**, *The fundamental group of surfaces parametrizing cuboids*,
  arXiv:2310.12710v3 (6 Jul 2026): "Theorem 2.1. Let n ≥ 2, let m > n, and let X ⊂ P^m_C be an irreducible
  projective complete intersection of dimension n with isolated singularities. Then π1(X(C)) = 0." Applies
  to every X_k (irreducibility of X_k follows as in Carlson Lemma 2.2). Status `written proof, unrefereed`.
- **Beukers-van Geemen**, *Rational cuboids*, unpublished notes, Utrecht 1995 — not obtained; described by
  van Luijk (face-cuboid surface as quotient of E × E).

### B.7 Double planes branched along six lines; Kummer surfaces

- **Matsumoto-Sasaki-Yoshida**, *The monodromy of the period map of a 4-parameter family of K3 surfaces and
  the hypergeometric function of type (3,6)*, Internat. J. Math. 3 (1992), 1–164 — **not obtained**
  (paywall). Matsumoto-Terasoma (Crelle 669 (2012)) and Hosono-Lian-Yau (IMRN 2021) likewise not read. These
  treat double covers of P^2 branched along six lines in general position.
- **Relevance (from Auel-Singer §4.3, verbatim):** "The discriminant double covers associated to the magic
  octic K3 surfaces all have branch sextics decomposing into unions of 6 lines; except in the case of
  Bremner's octic K3 surface, these sextics admit triple points. Degree 2 K3 surfaces that are ramified
  double covers of six lines in general position have been studied before [32, 44, 43, 35], but degree 2 K3
  surfaces that are ramified double covers of six lines arranged with triple points seem less studied."
- **Kummer case.** The classical fact that the double plane branched along six lines tangent to one conic is
  the (singular) Kummer surface of the Jacobian of the genus-2 curve branched at the six tangency points was
  not checked at a primary source in this pass (see Gaps). Related, read: Artebani-Laface-Testa, *On Büchi's
  K3 surface*, arXiv:1212.1426v2 (Math. Z.): "We study the Büchi K3 surface proving that it belongs to the
  one dimensional family of Kummer surfaces associated to genus two curves with automorphism group D4."
  Relevance: the six-square K3 surfaces X_6 and their intermediate quotients may be Kummer or
  Kummer-like; a Kummer structure gives explicit genus-0/1 curves (images of elliptic curves and theta
  divisors) to pull back to X_7.

---

## C. Conjectures, theorems and the conditional finiteness statement

### C.1 Exact statements used

- **Faltings (Mordell conjecture).** Faltings, *Endlichkeitssätze für abelsche Varietäten über Zahlkörpern*,
  Invent. Math. 73 (1983) — primary not re-read (paywall). Statement as given by A. Javanpeykar, *The
  Lang-Vojta conjectures on projective pseudo-hyperbolic varieties*, arXiv:2002.11981v1, "Theorem 3.6
  (Faltings). Let X be a smooth projective connected curve over k. Then X is Mordellic over k if and only if
  genus(X) ≥ 2." (k algebraically closed of characteristic 0; "Mordellic" = finitely many K-points for every
  finitely generated K ⊂ k and every model; for k = Q̄ this is Faltings 1983 over number fields.) The form we
  need: a geometrically irreducible curve over a number field K whose normalisation has genus ≥ 2 has
  finitely many K-points (finitely many singular points add finitely many more). `written proof,
  independently refereed`.
- **Weak Bombieri-Lang (weak Lang) conjecture** — as stated in van Luijk's thesis §3.4 following
  Caporaso-Harris-Mazur (J. AMS 10 (1997); primary not re-read): "Conjecture 3.4.1 (Weak Lang Conjecture) If
  X is a variety of general type defined over a number field K, then the set X(K) of K-rational points of X
  is not Zariski dense." `open`.
- **Strong and geometric Lang** (same source): "Conjecture 3.4.2 (Strong Lang Conjecture) Let X be any
  variety of general type, defined over a number field K. There exists a proper closed subvariety Ξ ⊂ X such
  that for any number field L containing K, the set of L-rational points of X lying outside of Ξ is finite."
  "Conjecture 3.4.3 (Geometric Lang Conjecture) If X is any variety of general type, the union of all
  irreducible, positive-dimensional subvarieties of X not of general type is a proper, closed subvariety Ξ."
  van Luijk: "the Strong Lang Conjecture is implied by the Weak together with the Geometric Lang Conjecture."
  For a surface, Ξ (Lang's exceptional / special set) is the union of the curves of geometric genus 0 and 1.
  `open` in general.
- **Unconditional input for X_9:** by BTVA Theorem 1.5 the geometric Lang conjecture *holds* for Ṽ = X̃_9:
  the union Ξ of its curves of geometric genus ≤ 1 is a finite union of curves, hence a proper closed subset
  (this is our one-line deduction from the definition; `written proof, unrefereed`, trivial).
- **General type:** Ṽ is of general type (Auel-Singer Lemma 1.1; also BTVA Lemma 2.2 for complete
  intersections of n − 2 quadrics in P^n, n ≥ 6, as quoted in BTVA §7: "Y is of general type if n ≥ 6 by
  Lemma 2.2"). So X̃_7, X̃_8 are of general type too (n = 6, 7).

### C.2 Draft of the conditional theorem for the nine-square surface

Notation. V = X_9 ⊂ P^8_Q, the six-quadric surface of magic squares of squares (coordinates z_c, entries
z_c^2). U ⊂ V the open subset where all z_c ≠ 0 and the nine values z_c^2 are pairwise distinct. A primitive
integral magic square of nine distinct squares gives a point of U(Q), and the 2^8 sign changes of the roots
give the same square; conversely every point of U(Q) gives such a square after clearing denominators and
dividing by the gcd (nonzero squares are positive, so positivity is automatic).

> **Theorem (conditional; draft).** Assume
> (BL) the weak Bombieri-Lang conjecture for Ṽ over Q: Ṽ(Q) is not Zariski dense in Ṽ; and
> (D) every geometrically irreducible curve C ⊂ V of geometric genus ≤ 1 is disjoint from U
> (equivalently: every curve of geometric genus ≤ 1 on V lies in the locus where some root vanishes or two
> entries coincide).
> Then there are only finitely many primitive 3×3 magic squares whose nine entries are distinct squares of
> integers.
>
> *Proof sketch.* Let Z be the Zariski closure of V(Q) in V; by (BL) dim Z ≤ 1. Let C be a 1-dimensional
> Q-irreducible component of Z. Since C(Q) is Zariski dense in C, C is geometrically irreducible (otherwise
> its rational points lie in the finite intersection of its Galois-conjugate components). If the geometric
> genus of C were ≥ 2, Faltings would make C(Q) finite, contradicting density. So C has geometric genus ≤ 1,
> and by (D) C ∩ U = ∅. Hence U(Q) ⊂ (finitely many points of Z), which is finite. □

Status: `conditional` (on BL and on (D)); the deduction is standard (it is the argument of García-Fritz's
Theorem 8 and of Vojta for Büchi surfaces), `written proof, unrefereed` as written here.

**Prior art for exactly this statement (not new):** Stoll-Testa §7 for the cuboid surface ("the
Bombieri-Lang conjecture would then imply that there are only finitely many distinct rational cuboids (up to
scaling)", conditional on a positive answer to their Question 7.5); for the magic-square surface, the
AI-generated note `THEOREM_INFINITY_CONSTRAINTS_2026-09-14_FROM_CODEX.md` §6 in
https://github.com/Kepler71/magic-square-of-squares (14 Sep 2026, in Russian: "Если U(Q) не плотно по
Зарискому в X, то его бесконечность возможна только за счёт кривой геометрического рода 0 или 1 с
бесконечным числом рациональных точек в U"), and statement C1 in Carlson's repository
(`experiments/genus1_bound/`, 2 Dec 2026; AI-written, "read by no person"), which credits both.

What is known about (D): the curves of genus ≤ 1 on V are finitely many (BTVA, unconditional). Known ones:
the 128 conics (in V ∖ U: at most three distinct entries) and the 16 genus-1 curves in the hyperplane
M = 0 (centre root zero, so outside U). Carlson (unrefereed) claims there are no other curves of genus 0. So
(D) is equivalent to: **every curve of geometric genus 1 on V other than possibly the 16 known ones lies in
V ∖ U**, plus Carlson's theorem. A weaker hypothesis suffices: (D') only curves defined over Q with
infinitely many Q-points need be excluded from U.

**What the theorem does NOT give.**
1. No non-existence: it is compatible with finitely many (possibly zero, possibly many) magic squares of nine
   distinct squares.
2. No height bound, no bound on their number, no algorithm: Bombieri-Lang is not effective (it gives no bound
   on the heights of points outside the exceptional curves), and Faltings' theorem gives no effective height
   bound for points on the genus ≥ 2 components.
3. Nothing over number fields without more: over a number field K the conclusion needs (BL) over K and (D)
   for curves over K. Over K = Q(i, √d), d a congruent number, Auel-Singer Prop. 3.4 gives infinitely many
   points with M = 0 on their "distinct but possibly zero" locus; these are excluded from our U only because
   we require nonzero roots. Magic squares of nine distinct nonzero squares do exist over number fields
   (Bremner I: over Q(√3, √133)), so no statement of the form "finitely many over every K" is unconditional
   or implied by the above.
4. It does not cover seven or eight squares: for X_7 and X_8 the same argument works verbatim with X_k in
   place of V and the corresponding open set U_k (seven/eight chosen entries nonzero squares, nine distinct
   entries), but hypothesis (D) for X_k is unknown and finiteness of the genus-≤1 curves on X_k is itself
   unknown (A.3, B.6). If X_7 carries a genus-0 curve, or a genus-1 curve of positive rank, meeting U_7, the
   seven-square conclusion is false, which is the project's constructive goal.
5. Under the strong Lang conjecture together with BTVA one gets the uniform version: for every number field
   L, only finitely many L-points of Ṽ lie outside the finite union Ξ of genus-≤1 curves. Again ineffective.

---

## D. Other rings, seven-square and near-miss examples

- **Number fields.** Bremner I: nine squares over Q(√3, √133) (degree 4, totally real) and the family over
  Q(i, √(μ^3 − μ)); a square of squares over a degree-27 field. Bremner II §4: infinite family of eight-square
  magic squares over Q(√3) from the rank-1 curve Y^2 = X(X^2 + 8X + 4), and a two-parameter family from the
  rank-2 curve Y^2 = X(X^2 + 2X − 2). Auel-Singer §3.2: squares of squares over Q(i, √5) ("a square over a
  field of smaller discriminant than Bremner's example over Q(i, √6)"), and Prop. 3.4 (congruent numbers).
- **Gaussian integers.** Sallows (April 2010, on multimagie): a seven-square magic square over Z[i] with
  magic sum 0 ("the two non-squared entries being 6 and −6"). Remark 3.5 of Auel-Singer: no magic square of
  squares over Z[i] with M = 0 beyond the trivial orbit (via E(Q(i)) ≅ Z/2 ⊕ Z/4 for y^2 = x^3 − x).
  O. M. Cain, *Gaussian integers, rings, finite fields, and the magic square of squares*, arXiv:1908.03236v2
  (2019): reformulation of the magic hourglass (a seven-square configuration) via fourth powers in Z[i]
  ("Theorem 4.1: If there exists x, y, z ∈ Z[i] such that […] then there exists a magic hourglass of
  squares"), and conjectures over Z/nZ. J. Jääskeläinen, J. Gebra Eyesus, *Complex magic squares and the
  squared Gaussian integer lattice*, Math. Magazine (online 2026), doi:10.1080/0025570X.2026.2627855 —
  **abstract only** (publisher blocked download): nonexistence results for squared Gaussian integer magic
  squares from origin-centred rectangles and rhombi.
- **Finite fields.** S. Hengeveld, G. Labruna, A. Li, *Magic squares of squares over a finite field*, in
  Commutative Algebra: 150 Years with Roger and Sylvia Wiegand, Contemp. Math. 773 (2021), 111–122,
  doi:10.1090/conm/773/15536 — **primary not obtained**; per the Montclair record, over Z_p (p odd) a magic
  square has an odd number of distinct entries, and for p ≡ 1 (mod 120) magic squares of squares with exactly
  3, 5, 7, 9 distinct entries exist. Low relevance for curves (local solubility is not an obstruction; cf.
  MN's local theorem).
- **Larger squares.** N. Rome, S. Yamagishi, *On the existence of magic squares of powers*, Res. Number
  Theory 11 (2025), no. 4, 91, arXiv:2406.09364v2: magic squares of squares exist for every n ≥ 4 (as cited
  by Auel-Singer: "in particular, an n × n magic square of squares exists for all n ≥ 4"). The 3×3 case is the
  only general-type one (Auel-Singer introduction: "the variety associated to 4 × 4 magic squares of squares is
  a Calabi-Yau sevenfold").
- **Seven-square examples over Q.** Only Bremner's (1999; found by search in Category VII, λ = 13,
  (p, q) = (9, 2)). Auel-Singer: it lies over a rational point of the orbit-7 octic K3 X and "it's purely a
  coincidence that E is a square in this fiber". Rathbun: lies on the rank-4 curve
  y^2 = x^3 − x^2 + 7528505392x + 671534074163712.
- **Magic hourglass.** The seven-square configuration in which the two side cells of the middle row are the
  non-squares (PTZ: "D and F for the hour glass, D and I for Enigma 1", cells A..I row by row; Buell's term). Bounded searches by Buell (centre < 25·10^24, coprime lines), Pech (to 10^13), PTZ (near
  solutions modulo 2^47, 2^57).
- **Near misses with nine squares and seven sums.** Sallows' LS1 (1997), the Lucas family (1876; Boyer: "The
  Lucas family is unfortunately proved unable to produce 8 magic sums"), Bremner I's parametrised families
  with all sums equal except the non-principal diagonal (degrees 8, 16, 20, … and the elliptic surface
  λ(λ^2 − 1)Y^2 = X(X^2 − 1) of rank 2), Choudhry's squares with seven correct sums and non-square magic sum
  (2006), Schweitzer MS4, Morgenstern's square from Duncan Moore's sixth triple of equal-area Pythagorean
  triangles (2017). For constructions: the near-miss families are curves on a *different* surface (squares of
  squares with seven of the eight linear conditions), not on X_k; they do not transfer directly.

---

## E. The eight seven-cell configurations: what is known for each

Labels 7.I–7.VIII are Boyer's (C. Boyer, *A search for 3x3 magic squares having more than six square integers
among their nine distinct integers*, draft v2, 16 Sep 2004, fig. 5, read on the rendered page), used also by
Chaffin and by Pierrat-Thiriet-Zimmermann (PTZ). Bremner's layout (Bremner II eq. (3)) is identical to ours
(a = S, b = D, c = m). "Released" = the two cells that need not be squares, as (row, column) of the displayed
square and as our index (i, j) of the entry m + iS + jD. Nodes from `hirzebruch_check.py` (2^3 per kept grid
line). Boyer's square-centre configurations are 7.I–7.VI, non-square centre 7.VII–7.VIII.

| Boyer | released (row,col) | released (i,j) | shape | kept grid lines / nodes |
|---|---|---|---|---|
| 7.I (Buell's "magic hourglass") | (2,1), (2,3) | (−1,1), (1,−1) | the two side cells of the middle row | 3 / 24 |
| 7.II | (2,3), (3,2) | (1,−1), (1,1) | two adjacent edge midpoints | 3 / 24 |
| 7.III | (3,2), (3,3) | (1,1), (−1,0) | edge midpoint + adjacent corner | 3 / 24 |
| 7.IV (Bremner-Sallows) | (2,1), (3,3) | (−1,1), (−1,0) | edge midpoint + non-adjacent corner | 4 / 32 |
| 7.V | (3,1), (3,3) | (0,−1), (−1,0) | two corners on one side | 4 / 32 |
| 7.VI | (1,3), (3,1) | (0,1), (0,−1) | two opposite corners | 5 / 40 |
| 7.VII | (2,2), (3,2) | (0,0), (1,1) | centre + edge midpoint | 2 / 16 |
| 7.VIII | (2,2), (3,3) | (0,0), (−1,0) | centre + corner | 3 / 24 |

(Check: Bremner's square has non-squares 360721 at (2,1) and 222121 at (3,3), and Boyer: "This example is of
configuration 7.IV"; in index form (−1,1), (−1,0), with (m : S : D) = (180625 : −41496 : 138600) — see
`prior/squares/`.)

**Known examples (over Q, distinct entries).** Only 7.IV: Bremner's square (Bremner I, 1999; Sallows
independently, per Boyer). No example is known for any other configuration over Q; no eight- or nine-square
example over Q.

**Examples outside the problem (other fields, signs, repeated entries).**
- 7.I over Q(√3): a whole one-parameter family on a conic. P. Michaud-Rodgers, *Magic Squares of Squares*,
  MA4K9 dissertation, University of Warwick, April 2019 (unrefereed undergraduate dissertation),
  https://warwick.ac.uk/fac/sci/maths/people/staff/michaud/fourthyearproject.pdf, §5: "Theorem 5.5. The variety
  H ∈ P6 is of dimension 2 and degree 16. It contains no lines. It has 24 singular points" (H = the hourglass
  surface); projecting from d he finds 32 lines on the image and lifts one to the conic c = a + b,
  e = α(a − b), f = α(2a + b), g = α(a + 2b), (2/3)(a^2 + b^2 + ab) = d^2 with α = 1/√3, i.e. the hourglass
  [a^2, b^2, (a + b)^2; ·, (2/3)(a^2 + ab + b^2), ·; (a − b)^2/3, (2a + b)^2/3, (a + 2b)^2/3] — "This is a magic
  hourglass with seven distinct entries in Q(√3)!" (example a = 7 + √3, b = 7 − √3, centre 10^2). "Unfortunately,
  since α = 1/√3 ∉ Q, this conic will not pass through any rational points on our surface, and checking the
  other 31 lines leads to the same conclusion." He also finds curves of degree 4 on H over Q(i, √3)
  (a = √−1·αg, d = −αg, e = √−1·f, b^2 + f^2 = (2/3)g^2, c^2 − f^2 = (2/3)g^2) — intersections of two quadrics in a
  P^3, so presumably of genus 1 (our reading). We re-checked the conic family with SymPy: all eight line sums
  equal 3d^2 identically, and the example has nine distinct entries (one of them, −44 + 14√3, negative)
  (`computer algebra / numerics only`). Its plane image is a conic of the type 4(a^2 ± ab + b^2) = 3m^2 discussed
  in the project brief; this is the same structure that gives Bremner's nine-square example over
  Q(√3, √133) (Michaud-Rodgers §5, eq. (20)).
- 7.VII and 7.VIII over Q(√3): Bremner II §4 gives an infinite family of *eight*-square magic squares over Q(√3)
  with non-square centre (configuration 8.III), from the rank-1 curve Y^2 = X(X^2 + 8X + 4), e.g. centre
  2^2·7·19; each contains seven-square boards for 7.VII and 7.VIII. And a two-parameter family from
  Y^2 = X(X^2 + 2X − 2) with eight squares where the ninth (m23) is not a square.
- Over Q(√3, √133) and Q(i, √(μ^3 − μ)) (Bremner I), Q(i, √5), Q(i, √6) (Auel-Singer §3.2): nine squares, so
  every configuration.
- Gaussian integers: Sallows (2010, on multimagie) — a 7.I hourglass over Z[i] with centre 0 and non-squares
  6, −6 (degenerate: centre zero). Gutierrez (multimagie, received April 2016 and April 2018): rational magic
  squares whose seven "square" cells are squares of Gaussian integers, i.e. ± rational squares —
  [113^2, (121i)^2, 132^2; 9839, 72^2, 23^2; (84i)^2, 25009, (49i)^2] (non-squares at (2,1), (3,2): configuration
  7.II; three negative cells) and [806425, (697i)^2, 678^2; −86641, 510^2, 779^2; 246^2, 1003^2, (535i)^2]
  (non-squares at (1,1), (2,1): 7.III). These are Q(i)-points of X_7 (equivalently Q-points of sign twists).
- Repeated entries: Boyer's page states that with nine square cells and repetitions allowed "any solution uses
  only 1 or 3 squared integers" (the 128 conics). We found no statement about seven squares with repetitions.
- Modular near-solutions: 7.I modulo 2^46 (Buell), 2^52 (Pech), 2^57 (PTZ); 7.VI modulo 2^59 (PTZ); Morgenstern
  builds full magic squares of squares modulo 2^N for every N (multimagie, 2012). PTZ: for all 7.I–7.VIII the
  square cells of a primitive solution are 1 mod 24 (local conditions never exclude a configuration).

**Searches (none found anything new), per configuration.**
- All of 7.I–7.VI (square centre): Boyer 2004 (centre c^2 for many factorisation types of c, up to ~10^30 for
  some types); Chaffin (~2008, square centre cell ≤ 10^28); MagicNumbers 2026 (centre root ≤ 10^8, non-square
  cells allowed negative); Rathbun 2010 (> 1.16·10^8 six-square squares tested); Rabern 2007 (method as Boyer).
- 7.VII–7.VIII (non-square centre): Boyer 2004 (centre up to ~3·10^17 for some types); Chaffin (centre ≤ 10^14);
  MagicNumbers (centre ≤ 5·10^10; three full opposite pairs needed).
- 7.I: Buell (centre < 25·10^24, coprime lines only), Pech (centre root ≤ 10^13), Morgenstern (three more
  searches, 2014), PTZ (A ≤ 5·10^12 modular).
- 7.II: PTZ partial search to A = 6.5·10^9 (A = centre root). 7.III: PTZ to A = 1.69·10^10. 7.V: PTZ to
  A = 1.6·10^10. 7.VI: PTZ modular search to A = 6.15·10^11.
- 7.I, 7.III, 7.IV: Bremner II's Category VII search. Category VII has non-squares at (1,1), (1,2), (3,2)
  (Bremner's a + c, −a − b + c, a + b + c); requiring one more of them to be square gives 7.I (release (1,2),
  (3,2)), 7.IV (release (1,1), (3,2)) or 7.III (release (1,1), (1,2)); searched over p + q + num(λ) + den(λ) ≤ 1000;
  only λ = 13, (p, q) = (9, 2), the known 7.IV square.

**Which pairs can be the two non-squares (Bremner).** Bremner II does not classify the pairs; it states that
for all sixteen six-square configurations there are infinite families and that a seventh square is a
hyperelliptic condition "in general of high genus". No author excludes any configuration: existence is open
for all eight, and for 7.I it is open even in the weak sense of curves over Q. The MagicNumbers chart analysis
(square centre ⇒ two full opposite pairs; non-square centre ⇒ three full opposite pairs) is consistent with
Boyer's counts D1/D2 of solutions of x^2 + y^2 = 2C.

---

## Gaps (searched for, not found) and the search record

**Not found anywhere (as of 2026-12-03):**
1. Any classification, or even a finiteness theorem, for curves of geometric genus 0 or 1 on the **seven-square**
   or **eight-square** surfaces X_7, X_8 (any of the 8 resp. 3 configurations). Individual curves are known:
   Michaud-Rodgers' 32 conics over Q(√3) and degree-4 curves over Q(i, √3) on the 7.I surface (section E);
   finiteness of genus-≤1 curves on the 96-node X_8 *whose lift to the node-branched cover keeps genus ≤ 1*
   follows from Miyaoka's Corollary 1.2 (`MIYAOKA.md` §4, our deduction). Closest classifications: Bremner II's
   enumeration of rational curves up to degree 14 on one six-square K3 (Category III); MN's genus-5 curves along
   19 congruent-number fibres (curves of genus 5, not ≤ 1); MN's degree-≥4 bound for rational formulas through
   the known example in its own pattern; Kepler71's slope census (genus-49 curves on X_9). The analogous
   question is open for the cuboid surface (Stoll-Testa Question 7.5), which has the numerical type of X_7.
2. Quasi-hyperbolicity of X_7 or X_8: no published criterion applies (BTVA threshold 73/145 nodes vs. ≤ 40/96;
   Bogomolov c1^2 > c2 fails; Roulleau-Rousseau fails).
3. A classification of curves of genus 1 on X_9 beyond the 16 centre curves: only the degree bound d ≤ 152
   (Carlson's repository; checked here against Miyaoka 2008, modulo the unrefereed node-branched double cover)
   and the quintic exclusion (Magma) in Carlson's repository.
4. Explicit symmetric differentials on X_7/X_8, or a check whether Carlson's ω_4 descends to / is regular on
   them: nothing.
5. Elliptic fibrations of the seven-square surfaces, intermediate (K3/elliptic) quotients of X_7 by subgroups
   of (Z/2)^6: no published computation found (Auel-Singer treat projections X_9 → X_6, X_5, X_4 only).
6. A second rational seven-square example, any eight-square example over Q: none.

**Primary texts obtained in the second pass:** Miyaoka 2008 (free from the journal archive at RIMS; `MIYAOKA.md`);
Caro-García-Fritz 2023/2025 (arXiv v1); García-Fritz's 2015 thesis (Queen's QSpace; gives Vojta's theorem
verbatim, as a secondary source); Stoll's Magma code for the cuboid surface; Michaud-Rodgers' dissertation
(2019); Morgenstern's multimagie notes; Boyer's 2004 search note (figures read from the rendered page).

**Primary texts still not obtained (statements above are from secondary sources and marked so), with what was
tried:** Hirzebruch 1983 and Barthel-Hirzebruch-Höfer 1987 (Birkhäuser/Vieweg books, no free copy found);
Pardini 1991 (De Gruyter paywall; EuDML record 153330 has no full-text link); Vojta 2000, Caporaso-Harris-Mazur
1997, Lang 1986, Hengeveld-Labruna-Li 2021 (AMS: HTTP 403 to scripts and a bot challenge that a headless browser
did not pass); Faltings 1983 (Springer; not tried further); Bogomolov 1977 (Russian, Doklady; Deschamps' exposé
used); Bogomolov-De Oliveira 2006; Matsumoto-Sasaki-Yoshida 1992, Matsumoto-Terasoma 2012, Hosono-Lian-Yau 2021
(paywalls); Robertson 1996 (Taylor & Francis paywall); Boyer 2005 (Springer paywall; only the beginning is on
multimagie.com); Jääskeläinen-Gebra Eyesus 2026 (open access, but both Taylor & Francis and the Helsinki portal
return 403 / a bot challenge; abstract only); Labruna's 2018 thesis (Montclair digital commons, 403);
Beukers-van Geemen 1995 (unpublished); Freitag-Salvati Manni 2016; Buell's preprint (scan without a usable
text layer; not OCRed); the "Kummer surface of six lines tangent to a conic" fact at a primary source.

**Search record (2026-12-03).** Web searches (titles abbreviated): "aiXiv Carlson rational curves magic squares";
"Bruin Thomas Várilly-Alvarado explicit symmetric differentials"; "Bremner On squares of squares II Acta
Arithmetica"; "Roulleau Rousseau canonical surfaces big cotangent bundle"; "García-Fritz Urzúa families
explicit quasi-hyperbolic"; "Pasten Büchi problem curves genus symmetric differentials"; "Deschamps courbes de
genre géométrique borné Bourbaki"; "Vojta diagonal quadratic forms Hilbert tenth problem pdf"; "Hirzebruch
arrangements of lines Kummer cover Chern numbers"; "Pardini abelian covers Crelle 1991 pdf"; "van Luijk On
perfect cuboids thesis"; "Beukers van Geemen rational cuboids"; "Hengeveld Labruna Li finite fields";
"Jääskeläinen Gebra Eyesus complex magic squares"; "magic square seven squares surface curves genus
classification"; "Prize Problem Ledger magic square of squares"; "Matt Parker $10,000 prize magic square of
squares". Direct reads: arXiv abstract pages for 2609.09351, 1912.08908, 1009.0388, 2609.18798, 2609.27625;
aiXiv record and API for 2612.00004; multimagie.com pages (SquaresOfSquares, SquaresOfSquaresSearch,
Problems, Enigmas) and PDFs (Bremner1, Bremner2, Buell, Sallows, Search, Supplement); MagicNumbers
research.html and research-data.json (213 documents); Chaffin's page; PPL 081; GitHub API for the
repositories in A.10. Not searched: MathSciNet, zbMATH (Carlson's Appendix C records a zbMATH search on
1 Dec 2026 with eight "squares of squares" documents), Google Scholar citation lists of BTVA and Auel-Singer.

**Prize status, other sources.** Prize Problem Ledger, "PPL 081: Boyer enigma #1 · 3×3 magic square using at
least seven squares" (https://prizeproblems.org/problems/081/, "Checked 2026.07.27", status "Reconfirm
sponsor"): "Top listed reward €1,000 Christian Boyer"; "Sponsor page remains online but its last recorded
winner update is from 2017." Matt Parker's US$10,000 bounty (Numberphile, "A Magic Square Breakthrough",
February 2025) is for a full nine-square magic square only; known to us only through web-search summaries
and MN's reading list — not verified at the video itself.

---

## Statements for Lean (elementary or finite, ready to formalise)

1. The node/arrangement table of B.1: for each D4-orbit of k chosen cells (k = 6..9), the number of grid
   lines contained in it, the number of remaining double points, and 2^(k−4)·m3 nodes; the orbit counts
   16, 8, 3, 1. Pure finite combinatorics on {−1,0,1}^2.
2. Hirzebruch's formula evaluated: c1^2 = 576, c2 = 768 for the grid arrangement with N = 2, and the
   sub-arrangement values (16, 80) and (128, 256) — as arithmetic identities only (the geometric meaning stays
   a named hypothesis citing Hirzebruch 1983 / Auel-Singer Theorem 2).
3. Roulleau-Rousseau quantity 2(K^2 − c2) + (3/2)ℓ for all twelve configurations of k = 7, 8, 9 (values in
   B.3): negative or zero — arithmetic.
4. BTVA threshold arithmetic: with χ's cubic coefficient (1/3)·2^(n−5)·2(n^2 − 13n + 34) and the A1 local
   coefficient 4/27, the least ℓ making the sum positive is 73, 145, 217 for n = 6, 7, 8 (reproduces their
   table; the inputs are named hypotheses).
5. The known example: all eight sums of the Bremner-Sallows square equal 541875; seven entries are squares;
   360721 = 137·2633 and 222121 = 151·1471 are not squares.
6. The conditional theorem of C.2 as a Lean statement with BL, Faltings and (D) as named hypotheses (the
   deduction is pure logic once "Zariski closure of rational points has dimension ≤ 1" is abstracted).

## Next (proposed follow-up tasks, by expected value)

1. **Referee Lemma G1-Z** (the double cover of X_9 branched exactly at the 256 nodes) by a person or a second
   model family; with it, the genus-1 classification on X_9 reduces to plane curves of degree ≤ 152 with the
   multiplicity profile of `MIYAOKA.md` (D(S1) table). Same for the 96-node X_8 cover (partial bounds only).
2. **Lift Michaud-Rodgers' curves**: the 32 conics and the degree-4 curves on the 7.I surface over Q(√3),
   Q(i, √3) — compute their twists and fields of definition on all eight X_7, and whether any Galois-twisted
   copy is defined over Q; the same projection-and-lift method (eliminate a variable, find lines on the
   projected intersection of quadrics, lift) should be run on all eight configurations.
3. **Port the Stoll-Testa method to X_7** (digest `STOLL-TESTA.md`) (explicit Picard lattice, classes of small degree with C·K ≤ 6,
   push-forward to a K3 quotient). Start with the 40-node configuration (released (0,−1), (0,1)) and the
   16-node one (released (0,0), (1,1)).
4. **Test Carlson's ω_4 on X_7 and X_8:** compute its pole/zero orders along the released cell lines; if a twist
   is regular, Carlson's first integral (15 lines, 2 conics) lists candidate rational curves on X_7 at once.
5. **Intermediate quotients of X_7** via Pardini building data (characters = even subsets of the seven cells):
   list the K3 and elliptic quotients and their fibrations; pull back their sections. Cross-check against
   Auel-Singer's 14 octic K3 surfaces and Kepler71's claimed decomposition of H^{2,0}(X_9) into 84 K3 and
   9 Horikawa pieces.
6. Obtain the missing primary texts listed in Gaps (a library or a human with a subscription: Hirzebruch
   1983, Pardini 1991, Vojta 2000 first) and replace the secondary quotations.

## Reproduction

`python3 -I literature/hirzebruch_check.py` (standard library only; exact `Fraction` arithmetic; < 0.1 s).
It prints Suciu's braid check, then for k = 6..9 every D4-orbit of chosen cells with its triple points,
double points, node count and Hirzebruch Chern numbers next to the complete-intersection formulas.

`python3 -I literature/miyaoka_bound.py` (standard library; about 90 s single-threaded): the Miyaoka
Theorem 1.3 (i) + Remark G degree bounds for genus-1 curves on X_9, X_8 (96 nodes) and X_7 (40 nodes);
see `MIYAOKA.md`.
