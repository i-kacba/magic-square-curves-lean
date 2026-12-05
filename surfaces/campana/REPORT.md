# Campana fibrations on the nine-square surface and its 128-fold cover

Does the nine-square surface, its plane orbifold or its 128-fold cover carry a fibration that would let abc act
through Orbifold Mordell? Written by an AI agent and refereed by an independent AI agent of another model family
([REFEREE.md](REFEREE.md)); nothing here has been read by a person. Computations are exact modulo primes, with a
lifting argument to characteristic zero. File references are relative to this folder.

## 1. Result

Exact finite-field certificates exclude fibrations onto a curve whose Campana orbifold base (inf-multiplicities) is of
general type on three models:
- the resolved nine-square surface W;
- the pair (W, E), with the 256 exceptional curves deleted (the model for boards with eight primitive progressions);
- the plane orbifold (P², the nine cell lines with weight 2).

They are computed here at p = 524287, recomputed independently at p = 65521 by the referee, and lifted to
characteristic zero. On the smooth 128-fold quasi-étale cover X, degrees three and four leave only the signature
(2,3,k≥7), and the degree-six exclusion for it is partial (§7).

**Scope.** These are statements about one mechanism: a fibration onto a curve with general-type Campana orbifold base,
to which abc applies through Orbifold Mordell. Where such a fibration exists, the mechanism gives only finitely many
fibres (finiteness on the base); the board points on those fibres would still need analysis. Excluding the mechanism
does **not** show that abc cannot imply finiteness for magic squares of squares by some other argument.

## 2. Setting

- V ⊂ P⁸: z_c² = ℓ_c(x), ℓ_c = x₀ + i x₁ + j x₂, c = (i,j) ∈ {−1,0,1}²; π: V → P², G = {±1}⁹/±1.
  W → V is the minimal resolution, E its 256 (−2)-curves, and V^reg = W ∖ E.
- Grid line L = (P,M,Q): f_L = 2z_M − z_P − z_Q, div f_L = 2D_L, D_L = {z_P = z_Q = z_M} over the coincidence line
  C_L = {ℓ_P = ℓ_Q}.
- X is the normalisation of V in k(V)(√(f_L/f_L₀)). Its deck group H = (Z/2)⁷ has characters χ_S, S an even set of
  grid lines. X is smooth and simply connected. Both facts are taken from the orbifold fundamental-group computation in
  the companion repository `magic-square-of-squares` (`side-attack/subagents/orbifold-nine/RESULTS.md`,
  `side-attack/detcover/RESULT.md`) and are not re-derived here.
- A fibration f with f*(p) = Σa_jF_j has **inf-multiplicity** m_p = min a_j. Its orbifold base (C, Σ(1 − 1/m_p)p) is of
  general type (GT) if deg(K_C + Δ) > 0 (Campana 2004 §1.2, §1.6; Campana 2005 §4; Javanpeykar 2026 §1).
- In the plane orbifold, a fibre component D of multiplicity a counts as a·m(D), with m(D) = 2 on a cell line and 1
  otherwise (Campana 2004, Def. 1.26). For (W, E), components inside the total transform of E are omitted from the
  minimum.

## 3. The mechanism and the reduction to degrees 4 and 6

**(a) Arithmetic.** Spread the resolved fibration out over a ring of S-integers. Outside S, a point meeting a marked
fibre away from the boundary has intersection multiplicity Σa_j I_v(y, F_j), which is zero or at least min a_j; so
points map to Campana points of the base. Points mapping exactly to a mark lie over finitely many values. Assuming abc
over number fields, Orbifold Mordell holds (Smeets 2017, Thm 5.3, after Elkies, Abramovich and Campana 2005), so the
image on the base is finite. Campana 2005 (Prop. 4.3, Cor. 4.7) treats the projection and, on smooth fibres, Faltings.
Singular fibre components need their own analysis. Precedents for the mechanism:
- Kebekus–Pereira–Smeets (Def. 11.1, Lem. 11.4, Thm 1.4) over a global function field of positive characteristic;
- Bartsch–Campana–Javanpeykar–Wittenberg (Thm 1.5, §5) for non-density on their threefolds.

Javanpeykar 2026 records that Orbifold Mordell is open for every general-type orbifold curve of genus ≤ 1 with finite
multiplicities.

**(b) The base is P¹.** W, X and the plane have irregularity zero, preserved by blow-ups. A regular 1-form on a base of
positive genus would pull back to a non-zero 1-form, whose 4th and 6th powers would already be pure-power tensors. Every
fibre meets the pull-back of a hyperplane positively, so dropping components in the total transform of E creates no
punctures.

**(c) The pull-back is a pure power.** Take a base section locally b(u)u^(−k)(du)^m with k = ⌊m(1 − 1/m_i)⌋, and a
vertical prime of multiplicity a ≥ m_i, with u∘f = t^a v (v a unit). The pull-back has the factor t^(m(a−1)−ka), whose
exponent is ≥ m(a/m_i − 1) ≥ 0, times a regular scalar times (a v dt + t dv)^m. Codimension-one regularity extends it
over the smooth surface, and across the nodes in the reflexive sense. It is non-zero and locally g·(df)^m, a pure m-th
power at every point (Campana 2004 §2.3 for the saturated-sheaf viewpoint).

**(d) The models.**
- *W:* all components count; the test space is the regular forms on W.
- *(W, E):* the test space is the reflexive forms on V, i.e. forms on V^reg. Outside a fixed set of bad primes, a board
  reducing to a node would make all three roots of one progression vanish; primitive progressions prevent this.
- *Plane orbifold:* the composite with π gives, by the ramification index m(D) along each component, a form on V^reg.
  So the test space is the **reflexive** forms, not the regular ones on W. Example at a node A²_{u,v}/±1: f = u² has
  multiplicity 2 on the image of u = 0, and f^(−2)(df)⁴ = 16(du)⁴ is reflexive. On the resolution chart q = u²,
  s = v/u it becomes q^(−2)(dq)⁴, with a pole on q = 0.
- *X:* X is smooth and forms pulled back from V^reg extend over the finite set above the nodes, so the test space is
  H⁰(X, S^mΩ_X).

**(e) Degrees.** On P¹ a section of degree m exists iff Σ_i ⌊m(1 − 1/m_i)⌋ ≥ 2m. Campana's minimal GT signatures
(2005, Conj. 4.5) give the tests. Raising weights or adding marks only helps.

| minimal signature | witness | usable test degree |
|---|---|---|
| (2,3,7) | 3+4+5 = 12 at m = 6 | 6 |
| (2,4,5) | 2+3+3 = 8 at m = 4 | 4 |
| (3,3,4) | 2+2+2 = 6 at m = 3; 4+4+4 = 12 at m = 6 | 3 or 6 |
| (2,2,2,3), (2,2,2,2,2) | ≥ 8 at m = 4 | 4 |

So degrees {4, 6} suffice for every GT signature, and degrees {3, 4} cover all signatures except (2,3,k≥7). Nothing
below 12 other than 6 works for the minimal (2,3,7); larger weights can add degrees, e.g. (2,3,8) also has degree 8.

## 4. Method

All linear algebra is exact modulo p = 524287 (degree 4 also modulo 524269). The engine is the one of
[../differentials/REPORT.md](../differentials/REPORT.md) and [../../nine/genus-one/REPORT.md](../../nine/genus-one/REPORT.md)
(`lib/symdiff.py`, `lib/modlin.py`, identical copies of `../../nine/genus-one/scripts/`). Its regularity criterion and
modular upper-bound lemma were refereed in [../../reviews/differentials/REPORT.md](../../reviews/differentials/REPORT.md).

**Rank-one test** (`rankone.py`, `rankone_support.py`). A binary form is a pure m-th power iff all 2×2 minors of its
2×m Hankel matrix of normalised coefficients vanish. For ω = Σc_iω_i, ω_i = z^{T_i}P_i/∏ℓ^{m/2}, the minors split into
G-isotypic components U, since z^T z^{T'} = z^{T⊕T'}∏_{T∩T'}ℓ. Component U involves only the monomials c_ic_j with
T_i ⊕ T_j = U.
1. If every U ≠ ∅ block spans all its monomials, a rank-one point lives in one character.
2. Within one character, the polar minors must be independent.
3. For deficient blocks, the kernels show which character pairs they touch; a support must be a clique of that graph,
   and each maximal clique's quadric system is solved by Singular (dim 0 ⇔ only the origin).

**Lifting.** A hypothetical pure-power tensor over a number field has an integral numerator vector with a unit
coordinate. Its reduction at a prime above p is a non-zero vector in the modular kernels of the integral conditions.
The evaluated, character-separated minors reduce too (units in the denominators, characters distinct). By homogeneity
it would generate a line in the zero locus, so affine dimension zero over F̄_p excludes it. One good prime suffices.
Positive modular nullities are only upper bounds in characteristic zero.

**Twisted spaces on X** (`twist.py`, `lib/series.py`). Multiplication by √f_S identifies a χ_S-eigentensor with a
section of S^mΩ(|S|h/2) on V^reg vanishing on Σ_{L∈S} D_L, with multiplicities. Parallel grid lines share their
coincidence line (x₂ = 0 for the lines i = const, x₁ = 0 for j = const), so multiplicities reach 3.
- Single lines: conditions split by the sign characters of the free roots into square-root-free identities on C_L.
- Shared lines: conditions are imposed sheet by sheet with a Taylor expansion transverse to C_L.

**Cover, degree 4:** `cover_tau.py`. **Cover, degree 6, stabiliser of index 2:** `rankone_pair.py` (linear stage) and
`rankone_pair_support.py` (support stage and Singular inputs), with helpers in `lib/cover_eval.py`.

## 5. Validation

- *Rank-one test* (`validate.py`, `validate_quadrics.py`). (θ_g + θ_g')², θ_g = z_g(X_g·w)/ℓ_g, is a pure square spread
  over two characters of S²Ω(2h).
  - Its explicit numerators lie in the computed kernels.
  - Its minors vanish at 1280/1280 points of V(F_p); those of θ_g² + θ_g'² vanish at none.
  - The certificate refuses this space, and every quadric written for Singular vanishes at its coefficient vector.
  - Carlson's ω₄ and ω₃ have non-zero minors.
- *Twisted spaces against orbifold Riemann–Roch* (`rr_check.py`, `data/rr_check.json`). By the holomorphic Lefschetz
  (Kawasaki) formula, only the 32|S| nodes with non-trivial inertia change χ, each by −(−1)^m(m+1)/4:
  χ(V, S^[m](n) ⊗ L_S) = χ(V, S^[m](n)) − 8|S|(−1)^m(m+1).
  At m = 1 with extra twist 6h, where the untwisted dimensions equal χ = 2016, computed = predicted:
  - 2048 for the five two-line orbits tried, {0,1}, {0,3}, {0,6}, {1,4}, {6,7} (parallel and crossing pairs);
  - 2080 for {0,1,2,3}, {0,1,3,4}, {0,3,6,7} (multiplicity 3 included);
  - 2144 for all eight lines.

  The referee recomputed {1,4} independently (2048 at p = 65521).
- *Errors caught by these controls and fixed before the final runs:*
  - missing multiplicities (2128 instead of 2048);
  - cosets split by characters without sections (affected only degree 4 at twist h; recomputed, same result);
  - doubled diagonal coefficients in the Singular inputs (ranks and supports unaffected; every Singular run redone).

## 6. Results on W, (W, E) and the plane orbifold

| degree | test space | result | data |
|---|---|---|---|
| 4 | regular on W: ⟨ω₄⟩ | not a 4th power | `data/validate.txt` |
| 4 | reflexive: 16 forms in 11 characters | 49 blocks U ≠ ∅: rank 105/105; 11 single characters full | `data/rankone_m4_p524287.json`, `data/rankone_m4_p524269.json` |
| 6 | regular on W: 0 | — | (table of ../../nine/genus-one/REPORT.md §6) |
| 6 | reflexive: 226 forms in 95 characters | 219/255 blocks full; 36 deficient (defect 41, 25078/25119); 95 single characters full; 130 touched pairs, 58 maximal cliques (2–5 characters, 8–30 variables), Singular dim 0 for all 58 | `data/rankone_m6_p524287.json`, `data/support_m6_p524287.json`, `data/cliques_m6.sing`, `data/singular_m6.txt` |

Remarks:
- The trivial isotypic block alone (rank 25/31 in degree 4) is not a test. The referee's example
  ω = (z_P + √−2·z_M + z_Q)τ over a grid line has trivial-character minors divisible by ℓ_P − 2ℓ_M + ℓ_Q = 0, yet is
  not a pure power.
- The referee recomputed every rank and all 58 clique verdicts with independent code at p = 65521
  (`referee/verify.py`).

**Conclusion:** no GT Campana fibration on W, on (W, E), or on the plane orbifold.

## 7. The cover X

dim T_S^m modulo p (upper bounds; 0 is a proof) for all 33 D4-orbits of the 127 non-trivial characters
(`data/twisted_dimensions.md`, `data/twist_m{3,4,6}_j0_p524287.json`):

| \|S\| (orbits, characters) | m = 3 | m = 4 | m = 6 |
|---|---|---|---|
| 2 (8, 28) | 0 | 4 each | {0,1}: 56, {0,2}: 112, {0,3}: 80, {0,4}: 72, {0,6}: 64, {1,4}: 88, {1,6}: 60, {6,7}: 80 |
| 4 (16, 70) | 0 | 0 | 8 orbits (25 characters) non-zero: {0,1,2,4}: 16, {0,1,3,4}: 32, {0,1,3,5}: 8, {0,2,3,5}: 72, {0,2,4,6}: 32, {0,2,6,7}: 32, {0,3,6,7}: 16, {0,4,6,7}: 16 |
| 6 (8, 28) | 0 | 0 | {0,1,2,3,4,5} (1 character): 40 |
| 8 (1, 1) | 0 | 0 | 0 |

Totals of twisted bounds: 0, 112 and 2600; 54 characters have positive degree-6 bounds. Grid lines are numbered as in
`lib/symdiff.py`: 0–2 are i = −1, 0, 1; 3–5 are j = −1, 0, 1; 6 and 7 are the diagonals.

**Degree 3.** H⁰(X, S³Ω) ≤ ⟨ω₃⟩ and ω₃ is not a cube. This excludes all signatures with a degree-3 test.

**Degree 4** (exact). For S = {i, j}, the spin coordinates (u_L² = g_L, v_L² = h_L, u_Lv_L = b_L) give four sections
u_iu_j, u_iv_j, v_iu_j, v_iv_j of O(h) ⊗ L_S. They are independent: divide by u_iu_j and put t_l = v_l/u_l; flipping an
endpoint root of line i outside line j changes t_i and fixes t_j. Multiplied by τ ∈ S⁴Ω(−h) they give four independent
twisted quartics, and the upper bound 4 gives T_S^4 = τ·H⁰(O(h)⊗L_S) in characteristic zero. All other T_S^4 vanish.

τ is generic: its catalecticant is non-zero at random points modulo 524287 (`data/cover_tau.txt`) and modulo 65521
(9154 at (29983, 6822); referee). For a pure quartic ω and σ ∈ H, ω − σ*ω is pointwise a scalar multiple of τ. Its
3×3 catalecticant is the sum of two matrices of rank ≤ 1, so it vanishes, and the difference is 0. Hence ω is
H-invariant, and §6 excludes it.

**Consequence:** a GT fibration of X must have signature (2,3,k≥7).

**Degree 6 (partial).** For (2,3,k≥7) the stabiliser K ⊂ H of the fibration fixes the three marked points (distinct
weights), hence acts trivially on the base, so the sextic lies in ⊕_{S ∈ K^⊥} T_S^6. The τ argument does not transfer:
the modular bounds (e.g. 56 for T_S^6 against 8 for H⁰(S²Ω(h)⊗L_S) at S = {0,1}) leave room for sextics that are not
τ-multiples. This is a modular comparison, not a proof that such sextics exist. Coverage:

| case | characters | status |
|---|---|---|
| K = H (index 1) | — | excluded by §6 |
| index 2, T_S^6 = 0 | 73 | excluded by §6 |
| index 2, S in the orbits of {0,1}, {1,6} | 8 | **excluded**: joint system on the touched coordinates (103 vars, 5293 quadrics; 88 vars, 3577 quadrics) dim 0, and the deficient single T_S-blocks (20, 36 vars) dim 0 (`data/pair_support.md`, `data/certificates/`) |
| index 2, S in the orbits of {0,4}, {0,6} | 12 | open: pure-twisted case closed (blocks of 48 and 40 vars, dim 0), joint Singular run stopped after 25 min |
| index 2, other active S | 34 | open, no joint run: 8 in the two-line orbits {0,2}, {0,3}, {1,4}, {6,7}; 25 four-line; 1 six-line. The linear stage (`data/pair_m6.json`) also leaves cross-block pure-twisted deficiencies for {0,2} (1) and {1,4} (3) |
| index ≥ 4 | — | open; no test designed |

**Target statement left open:** no non-zero element of H⁰(X, S⁶Ω_X) (modular bound 226 + 2600 = 2826) is a pure 6th
power. That would suffice for the remaining signature; the converse is not claimed. If [H:K] = 2, the invariant part of
the sextic is pointwise a sum of two 6th powers (Waring rank ≤ 2), which might give a more economical test.

**Open runs and expected cost** (single core, observed rates):

| run | expected cost |
|---|---|
| joint systems for {0,4} and {0,6} (`rankone_pair_support.py 6 0,4` etc.) | 40–50 min each to build (inputs 2–5 MB), Singular above 25 min each, end unknown |
| support stage for {0,3}, {6,7} | similar: about 1 h build each, Singular unknown |
| support stage for {0,2}, {1,4} | as above, plus a cross-block clique stage for the pure-twisted part (not implemented) |
| linear and support stages for the 8 four-line orbits and the six-line {0,1,2,3,4,5} | 10–25 min linear stage, about 1 h support stage, Singular unknown, per orbit |
| index ≥ 4 | the joint degree-6 test in 2826 variables: blocks of 10⁴–3·10⁴ columns, tens of CPU-hours of dense rank computations plus Gröbner bases of unknown size |

## 8. Behaviour on the controls

The statements are geometric (over Q̄) and say nothing about points. The board over Q(√17, √321),
(m, S, D) = (425, 304, 104), has entries 17, 121, 225, 321, 425, 529, 625, 729, 833. The no-go concerns fibrations and
permits it, as it must.

## 9. What is not checked

- The cover: degree 6 as in §7. The smoothness and simple connectivity of X and H = (Z/2)⁷ are taken from the companion
  repository.
- Characteristic-zero dimensions of the twisted sextic spaces: only modular upper bounds are known.
- No certificate over Q: everything rests on the lifting argument of §4 (degree 6 at one prime here; degree 4 and the
  surface/plane results also at 65521 by the referee).
- Not considered: covers that are not quasi-étale (rational points do not lift); orbifold structures with extra boundary
  (boards are not integral with respect to the coincidence lines); other uses of abc.

## References

- F. Campana, *Orbifolds, special varieties and classification theory*, Ann. Inst. Fourier 54 (2004), arXiv:math/0110051.
- F. Campana, *Fibres multiples sur les surfaces*, Manuscripta Math. 117 (2005), arXiv:math/0410469.
- A. Smeets, *Insufficiency of the étale Brauer–Manin obstruction: towards a simply connected example*,
  Amer. J. Math. 139 (2017), arXiv:1409.6706.
- S. Kebekus, J. V. Pereira, A. Smeets, Duke Math. J. 171 (2022), arXiv:1905.02795.
- F. Bartsch, F. Campana, A. Javanpeykar, O. Wittenberg, arXiv:2410.06643.
- A. Javanpeykar, *Calabi–Yau fibrations and orbifold Mordell*, arXiv:2611.27727.
- D. Carlson, aiXiv:2612.00004; its verification in [../../carlson/REPORT.md](../../carlson/REPORT.md).
