# Campedelli quotients, part 2: the lattice, the dictionary, and curves of small canonical degree

Track `campedelli`, second round (wound down early on the owner's instruction; see "State for resumption").
Status labels as in the repository README. Scripts in `part2/`; "computer algebra" means an exact computation by
them unless marked. Nothing in this part is refereed yet. Part 1 is `REPORT.md` (refereed; the referee's six
corrections are applied there).

## Outcome

1. **Dictionary between X_A and the Campedelli quotients, with nodes** (Proposition 1). X̃_A → S̃_A^L is an
   étale H_L-cover of the resolutions; curves of geometric genus ≤ 1 correspond; for a component Y over C:
   K·Y = s·K·C (s ∈ {1} in genus 0, s ∈ {1, 2, 4} in genus 1), s·C² = Y² + Σ Y·hY over the other translates,
   δ(Y) = s·δ(C) − ½ Σ Y·hY. *Written proof, unrefereed.*
2. **The lattice NS(S̃_A^L) is validated against every known curve** (Proposition 2). Coordinates
   (K·C; ρ_T·C) in the basis of K and seven orthogonal roots; classes of all known curves on all 125
   (configuration, labelling) pairs computed by a double-plane sign formula (Lemma 2.2) and checked: arithmetic
   genus integral and ≥ geometric genus, all intersections between distinct curves and translates ≥ 0, and
   **298/298 agreements** of C² with Y² + Σ_{h∈H_L−1} Y·hY computed independently from the local intersection
   table of `exotic/second/`; a second, purely numerical implementation agrees on all 1,066 classes compared.
   The two test curves sent in this round fit: on `7g` (Y² = −6) C² = −2, δ(C) = 2; on `7d` (Γ_A2,
   Y² = −10) C² = 14, δ(C) = 12 (Y is smooth, its H_L-translates meet it). *Computer algebra (exact) on top of
   written proofs, unrefereed.*
3. **Glue.** Every class found with odd coordinates has its odd support on a line of the Fano plane of
   characters (T₁, T₂, T₁ Δ T₂): consistent with NS/tors = ZK ⊕ A₁⁷ glued by the [7, 3, 4] code of that plane.
   Known curves generate the full unimodular lattice only up to index 2 (some labellings) to 16; the glue is
   therefore *conjectural* where not generated, and **the enumeration does not use it** (only the parity
   condition forced by K being characteristic).
4. **No lines on any X_A; no conic of P⁶ on any X_A maps birationally onto a plane quartic** (Theorem 3).
   Every conic on X_A lies over a line or in a cell hyperplane. *Computer algebra (exact, Gröbner bases over
   Q), unrefereed.*
5. **Theorem 4: complete for K·C ≤ 2, all eight configurations, all 125 labellings.** Every curve of geometric
   genus ≤ 1 on S̃_A^L with K·C ≤ 2 is an exceptional curve or a component over a census line or conic
   (or over the quartic Φ, on `7g` only). No new curve. *Written proof + computer algebra on top of the
   refereed line, conic, cubic and elliptic-quartic censuses; unrefereed.*
6. **K·C = 3 and 4: enumerated, partly closed** (section 3.3). All lattice candidates with K·C ≤ 3 (all
   arithmetic genera, p_a ≤ 4 being forced by Hodge index) and with K·C = 4, p_a ≤ 2 are listed per
   labelling. Every candidate is decided except those whose only plane realisations are (m = 1, e = 6) at
   K·C = 3 and (m = 2, e = 4) or (m = 1, e = 8) at K·C = 4. Closed beyond K·C ≤ 2: **no smooth rational
   curve with K·C = 3 on `7a`, `7b`, `7c`, `7f`** (every labelling), and **no curve with K·C = 3 and
   p_a ≤ 2 on `7a`**. The open cases are explicit plane problems (rational curves of degree 3 in P⁶ on X_A
   with birational sextic image; elliptic sextics with every cell of even order; quartics with a two-fold
   lift).

No new magic square with seven square entries, and no new curve, was found.

## 1. The dictionary

**Proposition 1.** *Let A be a seven-cell configuration, L an admissible Fano structure, f: X_A → S = S_A^L.*
1. *H_L acts freely on X_A, including on its 8·t₃ nodes; the 8 nodes over a triple point of A form one
   H_L-orbit and map to the unique node of S over it. Blowing up the nodes, f lifts to an étale H_L-cover
   f̃: X̃_A → S̃; each exceptional curve E_i of S̃ has eight disjoint preimages, each mapped isomorphically.*
2. *Let C ⊂ S̃ be an irreducible curve other than an E_i, Y a component of f̃⁻¹(C), s = |Stab_{H_L}(Y)|. On
   normalisations Ỹ → C̃ is étale of degree s, so g(Y) − 1 = s(g(C) − 1). Hence g(C) = 0 ⟺ g(Y) = 0, and then
   s = 1; g(C) = 1 ⟺ g(Y) = 1, and then s ∈ {1, 2, 4} (an étale elementary abelian 2-cover of a genus-one curve
   has rank ≤ 2).*
3. *K·Y = s·K·C, and with f̃*C = Σ_{h ∈ H_L/Stab} hY:  s·C² = Y² + Σ_{h ∉ Stab} Y·hY  and
   δ(Y) = s·δ(C) − ½ Σ_{h ∉ Stab} Y·hY. In particular a smooth Y can have a singular image C (its translates
   meet it), and for g = 0: C² − Y² = 2δ(C) − 2δ(Y) ≥ 0.*
4. *Plane data: with Γ = π(C) of degree e, m = deg(C → Γ) = 8/#(N(Γ) ∩ W_L), μ_i the multiplicity of Γ at
   the triple point of node i:  K·C = m e/2,  E_i·C = m μ_i/2,  and r_T·C = 0 unless T ∈ N(Γ).*
5. *(Referee's remark, recorded.) For a translate hY ≠ Y, Hodge index on Y − hY (orthogonal to K) gives
   Y·hY ≥ Y². If all seven translates are disjoint from Y then Y² ≤ 0, and Miyaoka's inequality on the
   Campedelli quotient gives K·C ≤ 37 (genus 0) or ≤ 42 (genus 1) — not checked here.*

*Proof.* (1) is part 1 (Proposition 1 there; free action refereed). (2) Normalisation commutes with étale base
change, so the normalisation of f̃⁻¹(C) is étale over C̃ and its components are the Ỹ; Riemann–Hurwitz. A
genus-one curve's maximal elementary abelian 2-quotient of π₁ is (Z/2)². (3) Projection formula
(f̃_*Y = s·C), (f̃*C)² = 8C² = (8/s)(Y² + Σ_{h∉Stab} Y·hY), and adjunction on both surfaces with K_X̃ = f̃*K_S̃.
(4) σ*π*Γ = Σ_{g ∈ G'/Stab_{G'}(C)} gC + 2Σ μ_i E_i (a form of multiplicity μ at a triple point vanishes to
order 2μ along the exceptional conic of the A1 point) and σ*π*O(1) = 2K; r_T·C: Lemma 2.2. ∎

**Bounds translated.** For a negative curve Y of genus 0 on X̃_A, the refereed bound K·Y ≤ 441 (Theorem F
review) gives K·C ≤ 441 for its image; the curve-catalogue search range of the geometry track (K·Y ≤ 331 /
335) translates identically (s = 1). For genus 1, K·C = K·Y/s. Smooth rational Y has Y² = −2 − K·Y (the known
values −4, −6, −10 are all of this form); its image C has C² = Y² + Σ Y·hY ≥ Y².

## 2. The lattice

**Basis and coordinates.** NS(S̃)/tors ≅ I_{1,7}, K characteristic, K² = 2, K^⊥ ≅ E₇(−1) (part 1, §6,
refereed). The seven orthogonal roots are indexed by the non-zero characters T ∈ W_L: ρ_T = E_i if T contains
the collinear triple of node i, and ρ_T = r_T = Δ_T/2 otherwise, Δ_T = M_T⁺ − M_T⁻ for a fixed diagonal M_T of
the quadrilateral of the four lines of T (chosen not to be a cell line). A class x is recorded as
(d; n) = (K·x; ρ_T·x), so that x = (d/2)K − ½ Σ n_T ρ_T,  x² = (d² − |n|²)/2,
**p_a(x) = (d² + 2d + 4 − |n|²)/4** (part 1 printed (d+2)² by an arithmetic slip; corrected there). Hodge index
(|n|² ≥ 0) bounds p_a ≤ (d² + 2d + 4)/4 for fixed d. Integrality of x² with K characteristic forces: the
number of odd n_T is 0 or 4 when d is even, 3 or 7 when d is odd.

**Lemma 2.2 (the r-coordinates).** *Let T ∈ N(Γ), Γ with normalisation P¹ and parametrisation F, D⁺ the
half of its preimage in the double plane z² = ∏_T l_c on which z = σ_T (a fixed square root along Γ), and
M'^± the halves of the diagonal M_T (z = ±√c_T·s·w on M = {s v₁ + w v₂}). Then
r_T·C = (m/2) Σ_j ε_j·mult_j over the points of Γ ∩ M_T other than the two vertices, with
ε_j = σ_T/(√c_T s w) = ±1 at the point. If Γ = M_T, r_T·C = −(m/2)·(side). For a component of the preimage of
a cell line c ∉ T, the factor m/2 becomes m/4.* (Projection formula along S → S/ker χ_T; at a vertex the halves
separate on the resolution unless Γ is tangent to M_T there; the vertex case is excluded by the code.)
Consistent square roots along one component are fixed on a basis of N(Γ) ∩ W_L and propagated by products
(`part2/nslattice.py`); every ε is checked to lie within 10⁻³⁰ of ±1 (60-digit evaluation of exactly ±1
algebraic numbers).

**Proposition 2 (validation; computer algebra).** For all 8 configurations and all 125 admissible labellings
(`part2/known_classes.py` → `known_<A>.json`), classes were computed for: the 69 lines through two crossing
points of the nine-line arrangement (any genus), every census conic over Q with all its Stab(A)-images, the
quartic Γ_A2 and the quintic of `surfaces/quotients/`, every component over the cell lines of A, the
exceptional curves; the census conics over quadratic fields, both conjugates and all Stab(A)-images, by the
numerical implementation (`part2/quadratic_conics.py`). Checks, all passed:
- p_a(class) is an integer ≥ the geometric genus computed by Riemann–Hurwitz;
- C·C' ≥ 0 for every pair of distinct curves, over all their translates;
- **independent check** (`part2/check_dictionary.py`): for every census curve over Q with a genus-0 lift and
  every labelling, C² from the lattice equals Y² (from `exotic/second/data/negativity.json`) plus
  Σ_{h ∈ H_L − 1} Y·hY computed from the local intersection table of `exotic/second/REPORT.md` §2.3 and the
  groups H_L, H_Y: **298 of 298 (curve, labelling) pairs agree**;
- **second implementation** (`part2/numclass.py`, numerical roots and Möbius-moved parameter): the same class
  (up to translates) on 1,066 of 1,066 classes compared (two labellings per configuration).

**Glue (conjectural where not generated).** Odd classes found (components of split cell-line preimages, one
line on `7b`): 15 on `7b`, each with odd support a line {T₁, T₂, T₁ Δ T₂} of the character Fano plane, as
predicted by the glue code "complements of character lines". The lattice generated by K, the roots and the
known classes has discriminant −4 on some labellings (index 2), −64 or −256 on others. Not proved in general.

## 3. Enumeration and decision

### 3.1 Candidates (`part2/enumerate.py`)

For d = K·C and p_a: all n ∈ Z⁷ with |n|² = d² + 2d + 4 − 4p_a, n_E ≥ 0 on node roots, the parity condition,
x·C' ≥ 0 for every known curve C' (all translates) with x ≠ [C'], and a plane realisation: m ∈ {1, 2, 4, 8}
with e = 2d/m ∈ Z, μ_i = 2n_E/m ∈ [0, e], non-zero r-coordinates in the annihilator of a stabiliser of order
m, and **C·gC ≥ 0 for every translate gC ≠ C** (x·gx = x² + Σ_{T∋c, r-root} n_T² for g = λ_c).

### 3.2 Decision rules (each a theorem used as stated)

- e ≤ 2: lines and conics with lifts of genus ≤ 1 are completely classified (refereed census, including the
  conics over quadratic fields); all their components are in the known list, so an unknown class with only
  such realisations is not effective.
- e = 3: no curve of genus ≤ 1 lies over a plane cubic (refereed branch census).
- (m = 1, e = 4): B_A = 0 is forced (a Fano line is never three concurrent lines); genus 0 means a conic of
  P⁶ on X_A mapping birationally onto the quartic: none (Theorem 3); genus 1: the elliptic quartics with
  B = 0 are only Φ on `7g` (refereed).
- other realisations: open.

**Theorem 3 (`part2/lines_conics_X.sage`).** Fix independent cells a, b, c ∈ A and write the other four as
l_e = Σ β_ek l_k; X_A = {x_e² = Σ_k β_ek x_k²}. Lines on X_A are the lines of P²_X tangent to (or through the
vertex of) the four diagonal conics C_e (condition Lᵀ adj(B_e) L = 0): **the ideal is empty for all eight
configurations**. A conic of P⁶ on X_A projects to a smooth conic Ω with C_e|Ω a square for all e (double
contact: Ω = B_{e₁} + LLᵀ with rank(Ω − λ_e B_e) ≤ 1, e ≠ e₁) or to a line covered twice (plane image of degree
≤ 2). The first system (Gröbner basis over Q, Ω non-singular by saturation) has no solution on `7d`, `7g`, and
on the others only L = 0 (Ω = C_{e₁}, inside a cell hyperplane) or L = ±i·(unit vector), where Ω is diagonal
and its image under squaring is a line. Hence no conic maps birationally onto a quartic.

**Theorem 4.** *For every configuration and admissible labelling, every curve of geometric genus ≤ 1 on S̃_A^L
with K·C ≤ 2 is an exceptional curve E_i or a component over a census line or conic, or over Φ (`7g`).*
*Proof.* K·C = me/2 ≤ 2 leaves (m, e) ∈ {(2,1), (1,2), (4,1), (2,2), (1,4)}; apply 3.2. ∎ (Independent of the
lattice; the lattice confirms it: every unknown candidate with K·C ≤ 2 is declared not effective, except on
`7g`, where the (m = 1, e = 4) candidates can only be components over Φ, whose class was not computed.)

### 3.3 Results (`part2/enumeration_summary.json`; candidates summed over all labellings)

K·C ≤ 4 with p_a ≤ 2, from `enumerate.py <A> 4 2` (known / not effective / open):

| A (labellings) | K·C = 1 | K·C = 2 | K·C = 3 | K·C = 4 | open types |
|---|---|---|---|---|---|
| 7a (12) | 24 / 0 / 0 | 192 / 896 / 0 | 0 / 848 / **0** | 16 / 160 / 960 | (2,4) |
| 7b (14) | 32 / 160 / 0 | 290 / 1960 / 0 | 0 / 3536 / 1920 | 0 / 288 / 8844 | (1,6); (1,8), (2,4) |
| 7c (14) | 12 / 208 / 0 | 296 / 2266 / 0 | 0 / 4288 / 3696 | 0 / 444 / 11320 | same |
| 7d (16) | 24 / 536 / 0 | 368 / 4152 / 0 | 0 / 4568 / 13600 | 0 / 312 / 35824 | same |
| 7e (17) | 30 / 640 / 0 | 399 / 5108 / 0 | 0 / 5572 / 18816 | 0 / 468 / 49136 | same |
| 7f (16) | 0 / 64 / 0 | 416 / 3104 / 0 | 0 / 2176 / 9216 | 48 / 336 / 16528 | same |
| 7g (16) | 24 / 512 / 0 | 368 / 648 / 3280* | 0 / 3864 / 13264 | 32 / 256 / 34992 | * = over Φ only |
| 7h (20) | 32 / 592 / 0 | 532 / 7732 / 0 | 0 / 3688 / 37184 | 24 / 360 / 98496 | same as 7b |

K·C = 3, all arithmetic genera (`enumerate.py <A> 3 4`, `part2/enumeration_d3_exhaustive.json`): open
candidates by p_a = 0, 1, 2, 3, 4 (no known curve has K·C = 3; every other candidate is not effective):

| A | p_a = 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| 7a | 0 | 0 | 0 | 3192 | 840 |
| 7b | 0 | 96 | 1824 | 6280 | 1344 |
| 7c | 0 | 288 | 3408 | 6826 | 1344 |
| 7d | 1056 | 1520 | 11024 | 11416 | 2064 |
| 7e | 2392 | 2416 | 14008 | 12770 | 2193 |
| 7f | 0 | 1152 | 8064 | 11200 | 2064 |
| 7g | 720 | 1520 | 11024 | 11416 | 2064 |
| 7h | 4688 | 5872 | 26624 | 20976 | 3400 |

All open K·C = 3 classes have the single realisation type (m = 1, e = 6).
The open (m = 1, e = 6) classes are rational curves of degree 3 in P⁶ on X_A with birational sextic image
(twisted cubics; plane cubics are impossible, X_A contains no plane) or elliptic sextics with all cells of even
order; the (m = 2, e = 4) classes are plane quartics whose lift splits into four components over S_A^L.

## Statements for Lean

Finite and ready to state (none formalised): (1) the parity condition on (d; n) for K characteristic and its
consequence p_a ≤ (d² + 2d + 4)/4; (2) the realisation table (m, e) for K·C ≤ 4; (3) Theorem 3 reduces to the
emptiness of explicit ideals over Q (certificates: the Gröbner bases printed by `lines_conics_X.sage`); (4) for
a given labelling, the list of known classes and the pairwise non-negativity checks (integer arithmetic).

## State for resumption

**Complete.** Proposition 1 (dictionary); Proposition 2 (lattice classes of all known curves, all 125
labellings, validated three ways); Theorem 3 (lines and conics on all X_A); Theorem 4 (K·C ≤ 2, all
configurations and labellings); the K·C ≤ 4, p_a ≤ 2 enumeration with decisions for all configurations;
the exhaustive K·C = 3 pass (all p_a), giving: no smooth rational curve with K·C = 3 on `7a`, `7b`, `7c`,
`7f`; nothing with K·C = 3 and p_a ≤ 2 on `7a`.

**Half-done.**
- The open K·C = 3 classes (one realisation type, (m = 1, e = 6)) and the open K·C = 4 classes: listed in the
  candidate files `cand_<A>_d3_p4.json`, `cand_<A>_d4_p2.json` (too large for the repository; regenerate with
  the commands below, a few minutes each).
- Glue: proved only where the known classes generate (discriminant −4 labellings give index 2). To finish:
  add one class with odd coordinates per remaining labelling (e.g. split halves of lines through a node).
- Validation against `surfaces/invariants/curve_catalogue.json` (130 curves with K·Y, Y², δ, nodes): only its
  two cases sent in this round (`7g`, `7d`) were compared (both fit, Proposition 2); the census curves were
  compared through `exotic/second/data/negativity.json` (298 pairs). A full comparison needs, per catalogue
  curve, the sum of the H_L-translate intersections, as in `check_dictionary.py`.
- Φ (`7g`): its class on S̃ is not computed (no rational parametrisation); compute it with a function-field
  divisor computation in Sage (`phi_twist.sage` has the function field).

**Next, in order.**
1. Close K·C = 3: classify twisted cubics on X_A with birational image. Same projection trick as Theorem 3:
   a rational plane cubic Ω ⊂ P²_X with C_e|Ω a perfect square for all four e (degree-6 forms); normalise Ω by
   PGL₂ and solve over Q (or show the ideal is the unit ideal). Plus elliptic sextics with B = 0 (plane side).
2. K·C = 4: the (m = 2, e = 4) quartics are within the running rational-quartic branch census; the (m = 1,
   e = 8) classes are rational quartics in P⁶ on X_A.
3. Use the per-class data (μ at the nodes, which characters split, the r-signs) as constraints for the plane
   searches: every open class fixes the multiplicities of the plane image at the triple points.

**How to rerun** (from the repository root unless stated; `.venv` Python, Sage 10.10):
`python seven/campedelli/part2/known_classes.py <A>` (≈ 1 min each) →
`python seven/campedelli/part2/quadratic_conics.py <A>` →
`python seven/campedelli/part2/check_dictionary.py` (3 min) →
`python seven/campedelli/part2/enumerate.py <A> 4 2` and `... <A> 3 4` (1–5 min each; write large `cand_*.json`,
not kept in the repository) → `python seven/campedelli/part2/summarise.py` (writes `enumeration_summary.json`);
`cd seven/campedelli/part2 && sage lines_conics_X.sage` (3 min).
