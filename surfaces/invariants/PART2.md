# Invariants, part 2: big cotangent criteria on quotients, maps to curves, conics, Picard comparison

Follow-up to `REPORT.md`, which is under review; nothing here modifies it. Names are as in `NAMES.md`.

## Outcome

1. **De Oliveira–Weiss / Asega–De Oliveira–Weiss (QS) bigness.** The QS criterion has an exact
   reformulation (§3.1): it holds for a surface Y with quotient singularities iff the orbifold Segre
   number s₂^orb(Y) = K_Y² − c₂^orb(Y) exceeds 6 Σ_y ℏ⁰_Ω(y). The local invariants ℏ⁰_Ω are ≥ 0, so the
   criterion needs s₂^orb(Y) > 0.

   Consequences, all negative *(written proof, unrefereed; uses the published local identity of
   Asega–De Oliveira–Weiss and Blache's formula)*. The criterion fails for:
   - every X_7, `8a`, `8b`, `8c` with their nodes;
   - every quotient of X_A by a subgroup of the sign group G that is of general type (all of them are
     quasi-étale, §3.2);
   - every quotient or cover of X_A that is étale in codimension 1.

   **Open route:** QS on singular models that are *not* canonical, obtained by contracting the smooth
   rational (−4)-curves to non-canonical cyclic quotient singularities, and on quotients by the
   reflection-type lifts of arrangement involutions (§3.3). This needs local invariants h¹_Ω of
   non-A_n singularities, which no one has computed. The necessary inequality can hold, so the route
   is not excluded.
2. **Maps to curves.** For all 28 surfaces and all their quotients there is no dominant rational map
   to a curve of genus ≥ 1, since q = 0. Every node-branched double cover computed also has q = 0
   (§4): all even unions of full node fibres for k = 7, and the full covers of `8a`, `8c` and of the
   nine-square surface. So no Albanese map is available. *[written proof + computer algebra mod 10009,
   unrefereed]*
3. **Conics.**
   - **The test.** Along a curve C, a cell whose line meets C with even multiplicity everywhere has
     l_c|_C = α_c·(square). Two such cells in A with α_c/α_d ∉ Q*² leave only finitely many rational
     points on the lift.
   - **The two six-tangent conics 3m² = 4(S² ± SD + D²).** On every 7-, 8- and 9-square configuration
     the tangent cells fall into two square classes with ratio 3, so all lifts are obstructed over Q and
     unobstructed over Q(√3).
   - **Over Q(√3).** The lifts have genus 0 exactly on `7f` (hourglass) and `7h`, 32 conics each. On
     `7f` these are Michaud-Rodgers' conics. Genus 1 occurs on `7b`, `7d`, `7e`, `7g`, `8b`, `8c`
     (Bremner's Q(√3) family lives on `8c` = 8.III). Genus 5 elsewhere, including Carlson's 9-square
     lifts. *[written proof, unrefereed + exact computation]*
4. **Picard ranks.** With Bremner's labels read off his figure (`NAMES.md`), the 16 six-square Picard
   ranks of Auel–Singer's Table 2 match our per-type values one by one, including node counts and
   isomorphic pairs (§6). They are now proven independently by the Picard track (`surfaces/picard/`).
   The resulting ρ(X̃_A) for `7a`–`7h` are 60, 57, 61, 56, 56, 58, 54, 54. The referee of
   `REPORT.md` §6 confirmed the conflict with Auel–Singer's lower bound 518
   (`reviews/picard-conflict/`).

## 3. Bigness criteria on X_A, its quotients and its covers

### 3.1 The QS criterion is an orbifold-Segre condition

Let Y be a normal projective surface with quotient singularities and Ỹ its minimal resolution, of
general type.

**QS criterion** (Asega–De Oliveira–Weiss, Part I, Theorem 2; as stated in Part II, (1.4), and in
Xu, arXiv:2609.27625, Theorem 4.1). Ω_Ỹ is big if

  Σ_{y ∈ Sing Y} h¹_Ω(y) > (c₂(Ỹ) − c₁²(Ỹ))/6,

where h¹_Ω(y) = lim inf h⁰(U_y, R¹σ_* S^m Ω)/m³. With only A₁ points (h¹_Ω = 4/27) this is BTVA's
ℓ > (9/8)(c₂ − c₁²). The CMS criterion is the case where Y is the canonical model; De Oliveira–Weiss
(arXiv:1912.09566, Theorem 1) is the case of A₂ singularities.

**Lemma 3.1** *(written proof, unrefereed)*. The QS inequality holds iff

  s₂^orb(Y) := K_Y² − c₂^orb(Y) > 6 Σ_y ℏ⁰_Ω(y),

where ℏ⁰_Ω(y) = lim sup dim[H⁰(Ũ_y∖E, S^mΩ)/H⁰(Ũ_y, S^mΩ)]/m³ ≥ 0. This matches the lim inf in the
definition of h¹_Ω, because the sum ℏ⁰ + h¹ has a limit. In particular the criterion needs
s₂^orb(Y) > 0, or ≥ 0 when Y is smooth.

*Proof.* Two published identities:
- Asega–De Oliveira–Weiss, Part II, §0: ℏ⁰_Ω(y) + h¹_Ω(y) = (c₂(y) − c₁²(y))/6, with the local Chern
  numbers of Wahl, Blache and Langer.
- Blache: s₂(Ỹ) = s₂^orb(Y) + Σ_y s₂(y) with s₂(y) = c₁²(y) − c₂(y) (De Oliveira–Weiss, remark after
  Theorem 1).

Substituting the second into the QS inequality gives
Σ h¹_Ω > −s₂^orb/6 + Σ(c₂(y) − c₁²(y))/6 = −s₂^orb/6 + Σ(ℏ⁰_Ω + h¹_Ω), i.e. s₂^orb > 6Σℏ⁰_Ω. ∎

Consistency checks with published numbers:
- A₁: ℏ⁰ = 11/108 (BTVA Prop. 3.3, cubic term) and h¹ = 4/27 = 16/108 sum to 27/108 = (3/2)/6.
- A₂: ℏ⁰ = 29/216 and h¹ = 67/216 (De Oliveira–Weiss, Prop. 2.1 and §2.1) sum to 96/216 = (8/3)/6.

So for nodal Y the criterion reads K² − c₂^orb > (11/18)ℓ. That is the same as BTVA's 8ℓ > 9(c₂ − K²),
since c₂^orb = c₂(Ỹ) − 3ℓ/2.

**Corollary 3.2** *(written proof, unrefereed)*.
- (a) X_A with its nodes. s₂^orb = 16 − c₂^orb is −4, −16, −16, −28, −28, −28, −28, −40 for `7a`–`7h`,
  and −8 for `8b`, −32 for `8c`: all fail. For `8a`, s₂^orb = 16 but 6Σℏ⁰ = (11/18)·96 = 58.7: fail. For
  `9a` it passes: 192 > 156.4, which is BTVA's theorem.
- (b) Any quasi-étale finite map. Let Y′ → Y be a finite map that is étale in codimension 1, of degree
  d, between surfaces with quotient singularities. Then s₂^orb(Y′) = d·s₂^orb(Y), because orbifold Chern
  numbers are multiplicative. Hence every quasi-étale quotient X_A/H, and every quasi-étale cover of X_A
  (Galois or not, any degree), has s₂^orb < 0 for k = 7 and fails the QS criterion.
- (c) For `8a` the node-branched double cover Z (`REPORT.md` §8) has s₂^orb(Z) = s₂(Z̃) = 32 > 0 and no
  singularities. Bogomolov applies to Z̃; the QS criterion adds nothing there.

### 3.2 Quotients by subgroups of the sign group

Let H ⊂ G = (Z/2)^{k−1} and Y = X̃_A/H.
- X̃_A → P̂ is a G-cover branched along the strict transforms L̂_c, with inertia ⟨e_c⟩, and along the
  exceptional lines E_p over triple points, with inertia ⟨e_p⟩, e_p = e_a e_b e_c.
- The only elements fixing a curve pointwise are e_c (c ∈ A) and e_p (p a triple point).

**Proposition 3.3** *(written proof, unrefereed)*. If Y is of general type, H contains no e_c and no
e_p. Hence H acts freely in codimension 1, and Corollary 3.2(b) applies.

*Proof.*
- If e_c ∈ H, then Y is a quotient of X̃_A/⟨e_c⟩. The latter has the function field of the six-square K3
  surface X_{A∖{c}}, so κ(Y) ≤ 0.
- If e_p ∈ H, then Y is a quotient of Y′ = X̃_A/⟨e_p⟩. For k = 7 the cover Y′ → P̂ is branched along all
  seven L̂_c and along E_q for q ≠ p, but no longer along E_p. So K_{Y′} is the pullback of
  K_P̂ + ½(branch) = ½H + Σ_q (1 − 3/2)E_q + ½ Σ_{q≠p} E_q = ½(H − E_p).
- That divisor is nef (H − E_p is the pencil of lines through p) with square 0. So κ(Y′) ≤ 1, and
  κ(Y) ≤ 1.
- The claim is used only for k = 7.
∎

All singularities of a quasi-étale X̃_A/H are A₁ points, over crossings of branch curves whose inertia
elements have product in H. Its canonical model has only canonical singularities.

### 3.3 What remains: reflections and non-canonical models

**Arrangement involutions.** Every projective involution of P² is a harmonic homology: it fixes a line
Λ pointwise and a centre O. A lift to X_A can fix a curve only over Λ (or over E_O if O is a triple
point of A). `involutions.py` lists the involutions of each arrangement:

| config | fixed lines Λ of the involutions in Aut(arr A) (n = number of points on Λ) |
|---|---|
| 7a | D = 0 (3), S = 0 (3; centre a triple point), m = 0 (3, branch) |
| 7b, 7e | none (Aut(arr) trivial) |
| 7c | S − D = 0 (4), 3m − S + D = 0 (4), 3m + S − D = 0 (4) |
| 7d, 7g | D = 0 (3) |
| 7f | D = 0, S = 0, S − D = 0 (3 each); S + D = 0, S − 2D = 0, 2S − D = 0 (5 each); m = 0 (3, branch) |
| 7h | S − D = 0 (4) |

For an involution ι of X̃_A with fixed curves F (smooth, disjoint) and k isolated fixed points, the
quotient Y = X̃_A/ι has k A₁ points and

  s₂^orb(Y) = (s₂(X̃_A) − K·F + 2F²)/2   (exact).

For a fixed component over Λ, K·C = 2^{n−2} and C² = 2^{n−2}(n − 5) for k = 7, so its term −K·C + 2C² is
2^{n−2}(2n − 11) < 0 for every Λ in the table (n ≤ 5). A fixed exceptional curve adds −4. Hence
s₂^orb(X̃_A/ι) < −32 before passing to a minimal or canonical model. Contractions in that passage can
raise it again (+2 per (−1)-curve, plus the local terms of new singularities), so these quotients are
not decided here.

**Non-canonical contractions of X̃_A itself.** The QS criterion may use any quotient-singular model in
the birational class. On X̃_A (k = 7) the smooth rational curves over lines with n = 3 have C² = −4 and
contract to cyclic quotient singularities of type 1/4(1,1), or [4, 2], [4, 4], … chains when they meet
nodes or each other. Their local term c₂(y) − c₁²(y) is 11/4 for 1/4(1,1), larger than the 3/2 of a
node. So s₂^orb of the contracted model can become positive: for `7a`, −64 + 1.5·40 + 2.75·N > 0 once
N ≥ 2.

On `7a` the 40 rational (−4)-curves lie over D = 0, S = 0 (16 components each) and the branch line
m = 0 (8 components). Each of these lines passes through triple points of `7a`, so every such curve
meets exceptional (−2)-curves. The available contractions are therefore chains and trees containing
both kinds of curve, not isolated 1/4(1,1) points.

The QS inequality itself needs Σ_y h¹_Ω(y) > 64/6 ≈ 10.7 for every seven-square surface. The nodes give
at most 40·4/27 ≈ 5.9. Whether 1/4(1,1) points and chains can supply the rest depends on h¹_Ω of those
singularities, which has not been computed (Asega–De Oliveira–Weiss treat A_n). Upper bound
h¹_Ω ≤ (c₂ − c₁²)(y)/6 = 0.46 for 1/4(1,1). This is the one bigness route for seven squares that
neither `REPORT.md` §8 nor Corollary 3.2 excludes.

**Decision.**
- The De Oliveira–Weiss / CMS criterion does not apply to any X_7, to `8a`–`8c`, or to any quotient of
  general type by sign changes or by any group acting freely in codimension 1.
- It does not apply to quasi-étale covers either.
- **Undecided** are the QS criterion with non-canonical contractions (needs h¹_Ω of 1/4(1,1) and short
  cyclic chains) and quotients by the reflection-type involutions of the table.

## 4. Fibrations and maps to curves

**Proposition 4.1** *(written proof, standard)*. For every one of the 28 surfaces, and every quotient of
X̃_A by a finite group, there is no dominant rational map to a curve of genus ≥ 1. In particular there is
no fibration over a curve of genus ≥ 1.

*Proof.*
- A dominant rational map from a smooth projective surface to a curve B of genus ≥ 1 extends to a
  morphism: the exceptional curves of the blow-ups needed are rational and map to points.
- Its Stein factorisation gives a fibration over a curve B′ → B, with H⁰(Ω_{B′}) ↪ H⁰(Ω_X̃).
- But q(X̃_A) = 0 (`REPORT.md` §4), and quotients have q ≤ q(X̃_A) = 0.
∎

**Quasi-étale covers.** π₁ of the smooth locus is normally generated by the meridians of the nodes, of
order 2, because π₁(X̃_A) = 1. So its abelian quotients are elementary 2-groups, dual to the even sets of
nodes. The double covers Z_S branched exactly at the nodes over an even set S of triple points
(`REPORT.md` §8) are therefore the natural abelian ones. Their irregularity is

  q(Z_S) = h⁰(X, I_W(d)) − (χ(O_X) − n_b/4),   p_g(Z_S) = p_g(X) + h⁰(X, I_W(d)),

with d = (k − 6) + |S|/2, n_b = 2^{k−4}|S| and W = ∪_{p∈S} W_p. Here W_p is half of the ramification
curve over one cell of p; distinct cells are chosen for distinct p. *(written proof, unrefereed: Riemann–
Roch for the 2-torsion Weil divisor D = (|S|/2)H − ΣW_p, non-Cartier at exactly the n_b branch nodes,
with correction −1/4 each, plus Serre duality.)*

Computed by `node_covers.py` (Singular over F₁₀₀₀₉; by semicontinuity a value 0 there gives q = 0 in
characteristic 0):

| config | size of S | branch nodes | d | h⁰(I_W(d)) | q(Z_S) | p_g(Z_S) | χ(O_Z) | K², c₂ of Z̃ | number of S |
|---|---|---|---|---|---|---|---|---|---|
| 6a | 2 | 8 | 1 | 0 | 0 | 1 | 2 | 0, 24 | 3 |
| 7a | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 10 |
| 7a | 4 | 32 | 3 | 0 | 0 | 7 | 8 | 32, 64 | 5 |
| 7b | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 6 |
| 7b | 4 | 32 | 3 | 0 | 0 | 7 | 8 | 32, 64 | 1 |
| 7c | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 6 |
| 7c | 4 | 32 | 3 | 0 | 0 | 7 | 8 | 32, 64 | 1 |
| 7d | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 3 |
| 7e | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 3 |
| 7f | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 3 |
| 7g | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 3 |
| 7h | 2 | 16 | 2 | 4 | 0 | 11 | 12 | 32, 112 | 1 |
| 8a | 2 | 32 | 3 | 24 | 0 | 55 | 56 | 256, 416 | 1 |
| 8a | 4 | 64 | 4 | 16 | 0 | 47 | 48 | 256, 320 | 1 |
| 8a | 6 | 96 | 5 | 8 | 0 | 39 | 40 | 256, 224 | 1 |
| 8b | 2 | 32 | 3 | 24 | 0 | 55 | 56 | 256, 416 | 1 |
| 8b | 4 | 64 | 4 | 16 | 0 | 47 | 48 | 256, 320 | 1 |
| 8c | 2 | 32 | 3 | 24 | 0 | 55 | 56 | 256, 416 | 1 |
| 8c | 4 | 64 | 4 | 16 | 0 | 47 | 48 | 256, 320 | 1 |
| 9a | 2 | 64 | 4 | 96 | 0 | 207 | 208 | 1152, 1344 | 1 |
| 9a | 4 | 128 | 5 | 80 | 0 | 191 | 192 | 1152, 1152 | 1 |
| 9a | 6 | 192 | 6 | 64 | 0 | 175 | 176 | 1152, 960 | 1 |
| 9a | 8 | 256 | 7 | 48 | 0 | 159 | 160 | 1152, 768 | 1 |

The 7-square rows cover every even union of full fibres. The 8- and 9-square rows take one S of each
size, including the full node set of `8a` (96 nodes) and `8c` (64), and Carlson's 256-node cover of
the nine-square surface. `6a` is a control case. There the double cover of a K3 surface branched at
an even set of 8 nodes must again be a K3 surface, and the computation gives q = 0, p_g = 1, χ = 2.

**Result** *(computer algebra mod 10009 + written proof of the formula; unrefereed)*. Every node-branched
double cover computed has q = 0. Equivalently h¹(X, O_X(D)) = 0, and h⁰(X, I_W(d)) equals χ(O_X) − n_b/4
exactly. The Albanese route therefore gives nothing for these covers. For k = 7 every double cover of this
kind was computed, so the abelian quasi-étale 2-cover branched over full fibres also has q = 0: its q
is the sum over the double covers it dominates.
Non-abelian quasi-étale covers, and even sets that are not unions of full fibres, are not covered.

**What q > 0 would give.** If some quasi-étale Z had q ≥ 1, its Albanese map would:
- contract all rational curves;
- send elliptic curves to translates of elliptic curves.

With a fibration over a curve of genus ≥ 2, every curve of genus ≤ 1 on Z lies in the finitely many
singular fibres. Through Z → X_A this controls only the curves of genus ≤ 1 on X̃_A whose lift stays of
genus ≤ 1, i.e. those meeting the branch nodes in ≤ 4 (genus 0) or 0 (genus 1) points.

For rational points no Chevalley–Weil lift is available, because the branching is in codimension 2 and
rational points may reduce to the nodes modulo arbitrary primes.

## 5. The even-cell (fixed-ratio) test for conics

**Statement** *(written proof, unrefereed)*. Let C ⊂ P² be a geometrically irreducible curve over Q
with infinitely many rational points, and A a configuration. Call c ∈ A *even on C* if l_c|_C has even
order at every point of the normalisation C^ν. Then l_c|_C = α_c·g_c² with g_c ∈ Q(C) and α_c ∈ Q*/Q*²,
and α_c is the class of l_c(P) at any rational point P of C off l_c.

If two even cells c, d ∈ A have α_c ≠ α_d, every rational point of X_A over C lies over the finitely
many points where l_c l_d = 0. Indeed x_c²/x_d² = l_c/l_d = (α_c/α_d)(g_c/g_d)², and the common scaling
cancels.

- For lines through a point where c and d meet, l_c/l_d is constant: the test of `REPORT.md` §7.
- For a smooth conic, a cell line is even iff it is tangent. Two distinct lines are never proportional
  along a conic.

**The two six-tangent conics** Q± : 3m² = 4(S² ± SD + D²) (`conic_test.py`, `conic_test.json`). Rational
points (2 : 1 : ±1).

| conic | tangent cells | class −1 | class −3 |
|---|---|---|---|
| Q− | (−1,0), (−1,1), (0,−1), (0,1), (1,−1), (1,0) | (−1,0), (0,1), (1,−1) | (−1,1), (0,−1), (1,0) |
| Q+ | (−1,−1), (−1,0), (0,−1), (0,1), (1,0), (1,1) | (−1,0), (0,−1), (1,1) | (−1,−1), (0,1), (1,0) |

Classes are up to a common factor. Each class has three cells and A misses at most two, so on every 7-,
8- and 9-square configuration both classes occur among the tangent cells. **The ratio class 3
obstructs every lift over Q and disappears over Q(√3).**

Lifts to X̃_A (geometric genus, number of components):

| config | Boyer | Q−: tangent in A, genus, components | Q+: tangent in A, genus, components |
|---|---|---|---|
| 7a | 7.VI | 4, 5, 8 | 4, 5, 8 |
| 7b | 7.IV | 5, **1**, 16 | 4, 5, 8 |
| 7c | 7.V | 4, 5, 8 | 4, 5, 8 |
| 7d | 7.II | 5, **1**, 16 | 5, **1**, 16 |
| 7e | 7.III | 5, **1**, 16 | 4, 5, 8 |
| 7f | 7.I | 6, **0**, 32 | 4, 5, 8 |
| 7g | 7.VIII | 5, **1**, 16 | 5, **1**, 16 |
| 7h | 7.VII | 6, **0**, 32 | 5, **1**, 16 |
| 8a | 8.II | 5, 5, 16 | 5, 5, 16 |
| 8b | 8.I | 6, **1**, 32 | 5, 5, 16 |
| 8c | 8.III | 6, **1**, 32 | 6, **1**, 32 |
| 9a | — | 6, 5, 32 | 6, 5, 32 |

Q+ and Q− are exchanged by the transpose (i, j) ↦ (i, −j), which maps each orbit to itself. So for a
configuration as a whole both columns describe lifts on its board images.

Consistency with independent sources:
- `7f`, Q−: 32 rational curves, conics in P⁶ since deg = 2^{n−2} = 2 with n = 3 branch points. These
  are Michaud-Rodgers' 32 conics on the hourglass surface over Q(√3). Check: his family has board
  a², b², (a+b)² in the top row and centre m = (2/3)(a² + ab + b²), so S = a² − m and D = (a+b)² − m.
  It satisfies 3m² = 4(S² + SD + D²) identically (sympy). That is Q+ in his orientation of the hourglass,
  with released cells (−1,1), (1,−1), the transpose of our representative.
- `8c`: genus-1 lifts over Q(√3) on 8.III, the configuration of Bremner II §4's Q(√3) family of
  eight-square squares.
- `9a`: genus 5, as stated by Carlson.
- `7h` (7.VII) carries a second family of 32 genus-0 conics over Q(√3). It is consistent with Bremner's
  Q(√3) examples for 7.VII.

The obstruction is a square class, not a local condition. It is the same phenomenon as on the lines of
`REPORT.md` §7, with classes −1, ±2, ±3, 6 there and class 3 here. For a search track the cheap filter
is: evaluate l_c at one rational point of the curve for each even cell c ∈ A, and compare the square
classes.

## 6. Six-square Picard ranks: label dictionary and one-by-one comparison

Bremner's labels are read off his figure (Acta Arith. 99, p. 290, black = non-square) and checked by
`names.py`. Auel–Singer, Table 2, number the orbits in Bremner's order.

| ours | Bremner = A–S orbit | nodes (A–S / ours) | ρ (A–S Table 2) | ours (`REPORT.md` §6.2) |
|---|---|---|---|---|
| 6m | I = 1 | 4 / 4 | 19 | 17…20, evidence 19 |
| 6k | II = 2 (≅ 13) | 8 / 8 | 20 | 18…20, CM-pattern Q(i) |
| 6p | III = 3 | 0 / 0 | 20 | 20 (Kummer, CM Q(√−3)) |
| 6a | IV = 4 | 12 / 12 | 20 | 20 (Stoll–Testa transfer) |
| 6o | V = 5 | 4 / 4 | 20 | 17…20, CM-pattern Q(√−6) |
| 6c | VI = 6 | 12 / 12 | 20 | 20 (Stoll–Testa transfer) |
| 6h | VII = 7 (≅ 14) | 8 / 8 | 19 | 18…20, evidence 19 |
| 6g | VIII = 8 | 8 / 8 | 18 | 18 (proven) |
| 6n | IX = 9 | 4 / 4 | 18 | 17…18 (proven), evidence 18 |
| 6f | X = 10 | 8 / 8 | 19 | 18…20, evidence 19 |
| 6b | XI = 11 | 12 / 12 | 19 | 19…20, evidence 19 |
| 6j | XII = 12 | 8 / 8 | 19 | 18…20, evidence 19 |
| 6d | XIII = 13 (≅ 2) | 8 / 8 | 20 | 18…20, CM-pattern Q(i) |
| 6i | XIV = 14 (≅ 7) | 8 / 8 | 19 | 18…20, evidence 19 |
| 6e | XV = 15 | 8 / 8 | 18 | 18 (proven) |
| 6l | XVI = 16 | 4 / 4 | 19 | 17…20, evidence 19 |

The isomorphic pairs 2 ≅ 13 and 7 ≅ 14 that Auel–Singer quote from Bremner are our `6k` ≅ `6d` and
`6h` ≅ `6i`, both over Q. Our other two pairs, `6a` ≅ `6c` and `6f` ≅ `6j`, hold over Q(√−2), and their
ranks agree too (20, 20 and 19, 19).

Status: these ranks, and the exact Picard numbers of the seven-square surfaces derived from them, are
proven in `surfaces/picard/REPORT.md` (Theorem K2, Corollary P1; unrefereed). The nine-square
conflict with Auel–Singer's Theorem 3 is settled in `reviews/picard-conflict/REPORT.md`:
- ρ ≤ 496 is refereed;
- their lower bound 518 is false, because of a wrong intersection number in their posted matrix;
- after local corrections that matrix has rank 424.

## 7. Reproduction

From the repository root, `.venv/bin/python` (numpy is now in `.venv`):

| script | output | time |
|---|---|---|
| `surfaces/invariants/names.py` | `names.json` (literature labels) | < 1 s |
| `surfaces/invariants/conic_test.py` | `conic_test.json` | 10 s |
| `surfaces/invariants/involutions.py` | `involutions.json` | 30 s |
| `SINGULAR=… surfaces/invariants/node_covers.py [names]` | `node_covers.json` | about 5 min in total |

All computations are exact: rational arithmetic and exact factorisation in sympy, and Singular over
F₁₀₀₀₉.

## 8. Statements for Lean

1. Lemma 3.1 as an implication between the two inequalities, given the two published identities as
   named hypotheses. It is pure arithmetic.
2. The conic data: for Q±, the tangency (discriminant 0) of the six cell lines, the values l_c(2, 1, ±1),
   their square classes, and ¬∃ q ∈ Q, q² = 3.
3. The Bremner/Boyer label dictionary as a finite check against the D₄-orbits.

## 9. Next

1. **h¹_Ω of 1/4(1,1) and of the chains [4,2], [4,4], [2,4,2], following Asega–De Oliveira–Weiss Part
   II.** Then the largest contractible configurations of rational (−4)-curves and nodes on `7a` (40
   nodes, many n = 3 conics). This is the one open bigness route for seven squares.
2. Explicit canonical models of the involution quotients of §3.3, mainly `7f`'s three n = 5 involutions
   and `7c`'s, to settle them.
3. Search tracks: run the even-cell test on every candidate curve before rank computations. Over
   Q(√3), the genus-1 lifts of Q± on `7b`, `7d`, `7e`, `7g` (16 curves each) are a natural place for
   Q(√3)-families of seven-square boards, analogous to Bremner's eight-square family on `8c`.
