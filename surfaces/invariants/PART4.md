# Invariants, part 4: curves of genus ≤ 1 with Y² ≥ 0, symmetric differentials on the hourglass, a catalogue

Follow-up to `PART3.md`. Names as in `NAMES.md`. X̃_A is the minimal resolution of a seven-square
surface: K = σ*O(1), K² = 16, c₂ = 80, c := 3c₂ − K² = 224. For an irreducible curve Y write
k = K·Y (canonical degree), g its geometric genus, h = g − 1 and δ(Y) = p_a(Y) − g. This builds on
`exotic/second/PART2.md`: Theorem N (δ ≥ k − 4g − 220), Theorem M and Proposition Δ.

## Outcome

1. **Curves of genus ≤ 1 with Y² ≥ 0: what is known (§1).** No degree bound follows. The region left
   open is now explicit, and four new kinds of necessary condition cut it down.
   - **Optimised Miyaoka bound.** Choosing the best α in Miyaoka's Theorem 1.3 (i) gives
     Y² ≥ (k − 3h)²/112 − 3k + 6h, i.e. δ ≥ (k − 3h)²/224 − k + 2h. This is quadratic in k and
     dominates Theorem N's linear bound for every k ≠ 224.
     - Consequences: Y² > 0 is forced once k ≥ 332 (g = 0) or k ≥ 337 (g = 1).
     - Negative curves have k ≤ 331 (genus 0) and k ≤ 335 (genus 1), instead of 441 and 447.
       For eight squares (K·Y even) the corresponding bounds are 954 and 958, instead of 1280.
   - **Lu–Miyaoka.** Their Theorem 1 (2), (4) gives Σ_p(r_p − 1) ≥ k − 220 − 4g extra branches, and as
     many ordinary nodes or ordinary triple points. Unibranch singularities do not help a curve.
   - **Hodge with the node curves.** Y² ≤ k²/16 − ½Σ_x (Y·E_x)².
   - **Campedelli translates.** Take a fixed-point-free H ≅ (Z/2)³ ⊂ G_A (12 to 20 per configuration)
     and Y with trivial stabiliser in H. Let C be the image of Y in the Campedelli quotient. Then:
     - C² ≥ (k − 3h)²/14 − 3k + 6h;
     - Y meets its seven translates with total multiplicity T_H ≥ 7C²/8 (Hodge on Y − hY gives
       Y·hY ≥ Y²);
     - a curve disjoint from its translates has k ≤ 37 (g = 0) or k ≤ 42 (g = 1).
   - **No global bound, and why.**
     - Neither the nine-square trick (node-branched double cover) nor the Campedelli quotient gives one,
       because c₂ ≥ K² on every smooth or quasi-étale model they produce.
     - The one seven-square model with K² > e_orb (the hourglass product, and its orbifold X′) gives
       nothing beyond the Riemann–Hurwitz bound K·C ≤ 4g − 4 + N₁ of `PART3.md`.
   - The hypothetical infinite family that no input excludes is stated in §1.3.
   - Status: written proof from refereed inputs (Miyaoka 2008; Lu–Miyaoka 1995), exact arithmetic
     (`region.py`), unrefereed.
2. **Symmetric differentials on the hourglass (§2): H⁰(X̃_7f, S^mΩ) = 0 for every m ≤ 15.**
   - The computation is exact linear algebra on the product-quotient model.
   - Already the 16 points 1/4(1,1) alone kill every G-invariant form on H₁ × H₂. So there is no
     symmetric differential of degree ≤ 15 even on X̃_7f minus the 24 node curves.
   - It agrees with the independent character scan of `surfaces/differentials/` for m ≤ 8.
   - Bigness of Ω_X̃ is still undecided, so finiteness on `7f` is not proved. There is no evidence for
     the bigness route.
   - Status: computer algebra (exact modulo a prime; a zero kernel is a proof). It rests on the
     refereed product-quotient model and the refereed local criterion of `PART3.md` §1.1.
3. **Catalogue of the known curves of genus ≤ 1 (§3, `curve_catalogue.json`)**, with (K·Y, Y², δ, node
   incidence) on the resolution, as a validation set for the lattice enumerations.
   - 130 entries on `7a`–`7h` in this round, 154 after `PART5.md` §1–§3 (the lines through P₀ and the
     two-cusp quartic): every census line and smooth conic (over Q and over quadratic fields),
     the cell-line lifts, and the `7d` quartic.
   - Every census record passes three checks: its r and genus agree with the census, adjunction agrees
     with the orbit formula, and the 91 records over Q agree with `exotic/second/data/negativity.json`.
   - **New: three more curves of genus one with Y² = 0**, all on `7g`, over Q(√3), Q(√−2) and Q(√−3)
     (K·Y = 8, δ = 4). They come from census conics over quadratic fields, which `negativity.py`
     skipped. With the `7h` example there are four.
   - Not computed: the `7d` quintic of `surfaces/quotients/` and the census quartic with two cusps.
4. **`PART3.md` corrected** as the referee asked: the catalogue (−6 on `7g`, −10 on `7d`; the table
   retitled as conics), the scope of the index-two lemma, and the language points. A revision note is
   at the top of that file.
5. The task "prove the ratio bounds for all chains and stars" was not started.

## 1. Curves of genus ≤ 1 with Y² ≥ 0 on a seven-square resolution

### 1.1 The region (task 1a)

**Proposition 1.1** *(written proof, unrefereed; inputs refereed)*. Let Y ⊂ X̃_A be irreducible of
geometric genus g ≤ 1, h = g − 1, k = K·Y, and n_x = Y·E_x for the node curves E_x.

- (i) *Miyaoka, α optimised.* For all α ∈ [0, 1], (α²/2)A − 2αB + 224 ≥ 0, with A = Y² + 3k − 6h and
  B = k − 3h (Theorem 1.3 (i), `literature/MIYAOKA.md`).
  - If Y² ≥ −k, the minimum is at α* = 2B/A ≤ 1. The inequality is then equivalent to
    Y² ≥ (k − 3h)²/112 − 3k + 6h, or δ(Y) ≥ (k − 3h)²/224 − k + 2h.
  - The α = 1 case is Theorem N (a). Since (k − 224)² ≥ 0, the optimised bound is at least as strong
    for every k, and equal only at k = 224.
- (ii) *Negative curves.* For Y² < 0 the only case with Y² < −k is a smooth rational curve
  (Y² = −2 − k), where α = 1 gives k ≤ 220. Otherwise (i) applies.
  - Genus 0: k ≤ 331. Genus 1: k ≤ 335.
  - Eight squares (c = 640; K = 2H there, so K·Y is even): 954 and 958.
  - These replace 441 / 447 / 1280 of Theorem N (b) as the search range for lattice enumerations of
    negative classes.
- (iii) *Hodge with node curves.* The E_x are orthogonal to K and to each other, with E_x² = −2. So
  Y² ≤ k²/16 − ½Σ_x n_x². With (i): Σ_x n_x² ≤ 2(k²/16 − Y²) ≤ (3/28)k² + 6k + O(1).
- (iv) *Lu–Miyaoka, Theorem 1 (2) and (4).* Their hypothesis, some multiple of K + Y effective, holds
  because p_g = 7. Here χ_top(Y) = 2 − 2g − Σ_p(r_p − 1), with r_p the number of branches at p.
  - Σ_p (r_p − 1) ≥ k − 220 − 4g;
  - n_ord(Y) ≥ k − 220 − 4g, the number of ordinary nodes and ordinary triple points;
  - other singularities only add positive terms to their inequalities.

Thresholds, exact (`region.py`, `region.json`):

| k = K·Y | 100 | 300 | 332 | 336 | 338 | 400 | 448 | 1000 | 2000 |
|---|---|---|---|---|---|---|---|---|---|
| min Y², g = 0 | 0 | 0 | 2 | 14 | 20 | 246 | 468 | 5978 | 29816 |
| min Y², g = 1 | 0 | 0 | 0 | 0 | 8 | 230 | 448 | 5930 | 29716 |
| Hodge max k²/16 | 625 | 5625 | 6889 | 7056 | 7140 | 10000 | 12544 | 62500 | 250000 |

So the region not excluded is:
- **k ≤ 331 (g = 0) or k ≤ 336 (g = 1):** every 0 ≤ Y² ≤ k²/16 − ½Σn_x² with Y² ≡ k (mod 2).
- **Above that:** Y² ≥ (k − 3h)²/112 − 3k + 6h. Asymptotically the class lies in the cone
  {Y² ≥ (K·Y)²/(7K²)} of NS ⊗ R, i.e. between 1/7 of the Hodge maximum and the maximum.
- **In both ranges:** at least k − 220 − 4g extra branches and as many ordinary nodes or triple points
  (iv).

For bounded k the curves are finite in number. Curves of bounded canonical degree form a bounded family,
and a positive-dimensional family of curves of genus ≤ 1 would sweep out a surface of general type.
Finiteness is therefore equivalent to a uniform bound on k.

### 1.2 Covers and quotients (task 1b)

**Why the nine-square trick works there.** The orbit divisor D of a plane curve of degree d under the
covering group is numerically 2dK minus node terms, so D² ≈ (K·D)²/K². For D ≡ tK with t → ∞,
Miyaoka's inequality at α = 2/t tends to 3c₂ − K² − 2K² = 3(c₂ − K²). It is violated for large t
exactly when K² > c₂ on the surface used. On the nine-square double cover K_Z² = 1152 > c₂ = 768.

**Seven squares, node-branched covers.** A double cover branched at an even set of ℓ nodes has
K_Z² = 32 and c₂(Z) = 160 − 3ℓ. The even sets of full fibres have ℓ ∈ {16, 32}, so c₂(Z) ≥ 64 > 32.
Any quasi-étale cover of a nodal model keeps e_orb/K² = (80 − 3ℓ/2)/16 ≥ 20/16 > 1. Nothing follows
*(written proof, unrefereed)*.

**The Campedelli quotient.** The cover X̃_A → S = X̃_A/H is étale of degree 8, so σ = c₂/K² = 5 on S as
on X̃_A.
- Take Y with H ∩ Stab(Y) = 1, so the seven translates hY (h ≠ 1) are distinct, and let C be its image
  in S. Then K_S·C = k, g(C) = g and C² = Y² + T_H.
  - T_H = Σ_{h≠1} Y·hY counts intersection multiplicities.
  - Hodge index on Y − hY, which is orthogonal to K, gives Y·hY ≥ Y² (referee of this report). Hence
    C² ≥ 8Y² and T_H ≥ 7C²/8.
- Miyaoka on S (c = 3·10 − 2 = 28) is Miyaoka on X̃_A for the divisor Σ_h hY (Remark G). It gives
  **C² ≥ (k − 3h)²/14 − 3k + 6h**, eight times the quadratic coefficient of 1.1 (i). Consequences:
  - T_H ≥ (7/8)C² ≥ (7/8)((k − 3h)²/14 − 3k + 6h);
  - if Y meets none of its seven translates (T_H = 0), then C² = Y² ≤ 0, and Miyaoka on S gives
    **k ≤ 37 (g = 0), k ≤ 42 (g = 1)** (`region.json`). The earlier 289/336 were weaker relaxations.
- Hodge on S (C² ≤ k²/2) is consistent with this, so no global bound follows. *(written proof,
  unrefereed; the strengthening is the referee's)*

The full G_A-orbit (64 elements, Remark G) gives the analogous constraint on the plane image:
- the orbit divisor has D² = 64d² − 64 Σ_p μ_p² and K·D = 32d (`exotic/second/REPORT.md` §2.3);
- so Σ_p μ_p² ≤ (6/7)d² + O(d), where μ_p is the multiplicity of the plane image at the kept triple
  point p.

**The hourglass (`7f`)** has the only seven-square model with K² > e_orb (X′: 32 > 16; the `7h`
contraction of `PART3.md` §2 has 32 > 28 but no known smooth cover).
- The orbit divisor of a plane curve of degree d satisfies, on X′:
  - C_{X′}² = 128d²;
  - K_{X′}·C_{X′} = 64d.

  So C_{X′} ≡ 2dK_{X′}, because the plane class is 2K_{X′} there.
- On H₁ × H₂ (K² = 512, c₂ = 256) Miyaoka's inequality for the preimage contradicts large d only if
  the ramification sum of the orbit over the 40 singular points is below (64/3)d.
- `PART3.md` P1, summed over the orbit, forces that sum to be at least 32d − 2n(g − 1) ≥ 32d.
- The cause is that every plane curve of degree d meets each of the sixteen (−4)-curves in 4d points.
  So the lifts to the product have genus growing like d, and Miyaoka on the product never beats
  Riemann–Hurwitz there.
- *(written proof, unrefereed)*

### 1.3 What is not excluded, and what would exclude it (task 1c)

What no available input excludes is an **infinite sequence of distinct irreducible curves Y_n of
genus ≤ 1 with k_n = K·Y_n → ∞** such that:
- Y_n² ≥ (k_n − 3h)²/112 − 3k_n + 6h > 0, so δ(Y_n) ≥ k_n²/224 − k_n − O(1);
- at least k_n − 224 extra branches and k_n − 224 ordinary nodes or triple points;
- Σ_x (Y_n·E_x)² ≤ (3/28)k_n² + O(k_n);
- for every free H ≅ (Z/2)³ with trivial stabiliser of Y_n, T_H(Y_n) ≥ (7/8)C_n² ≥ k_n²/16 − O(k_n);
- the classes [Y_n] are pairwise distinct. A linear system contains only finitely many members of
  genus ≤ 1, by Theorem M (ii) of `exotic/second/PART2.md`. Each Y_n is either defined over K_A, or
  moves in a pencil whose genus ≤ 1 members are finite in number.
- if the plane image is smooth, it has two or three free cells (Proposition Δ; one free cell bounds d);
- on `7f` additionally K·Y_n ≤ 4g − 4 + N₁, so the number N₁ of incidences with the exceptional curves
  grows at least linearly.

A pencil of genus-≤ 1 curves is impossible because the surface is of general type. The lattice cannot
exclude the family on its own either: the cone of §1.1 contains lattice points of every large degree.

Any one of the following would exclude it:
- (a) bigness of Ω_X̃ (Bogomolov; §2 finds no symmetric differentials on `7f` for m ≤ 15);
- (b) a Miyaoka-type inequality valid when c₂ > K² (Miyaoka's Remark C; open);
- (c) a uniform bound on the number of ordinary nodes and triple points of curves of genus ≤ 1. With
  Lu–Miyaoka's Corollary 1 this gives finiteness.
- (d) on `7f`, a uniform bound on N₁.

The known curves with Y² = 0 (§3) are four genus-one conic lifts with k = 8 and δ = 4.
- The `7h` example is a full fibre of a genus-5 fibration (`exotic/second/PART2.md` §1.3).
- Whether the three `7g` ones are fibres in the same way has not been checked.

## 2. Symmetric differentials on the hourglass (task 2)

### 2.1 Method (`hourglass_symdiff.py`)

**Model.** X′ = (H₁ × H₂)/G as in `exotic/REPORT.md` and its review:
- H₁: v² = u³ − 1, h_λ² = (u − λ)v;
- H₂: v² = u(u³ − 1), k_λ² = u(u − λ)v;
- G = ⟨e_1, e_ω, e_ω², τ⟩ with τ² = e_1e_ωe_ω².

**Bases.** Each H⁰(H_i, K^a) splits into the 16 characters of G. The χ-part is R(u)·M_χ·du^a, with
M_χ = v^ε Π h_λ^{a_λ} and R in an explicit space u^j/D(u), whose dimension comes from the valuations at
the four branch values. The dimensions sum to h⁰(K^a) = 8(2a − 1) (and 9, 1) for every a: checked.
The G-invariant products are the blocks χ ⊗ χ̄.

**Local expansions.** At each branch point the uniformiser w is chosen with w⁴ = u − λ, 1/u or u.
- Its stabiliser generator is e_λτ (or τ⁻¹), acting by i. This is checked on every expansion: the
  exponents satisfy i^{n+a} = χ(generator).
- The 16 quarter points are the matching-label pairs, 4 orbits each. The 24 nodes are the other pairs,
  2 orbits each. Expansions at g·Q are χ(g) times those at Q.

**Conditions.** Use the toric criterion of `PART3.md` §1.1 at 1/r(1,1), with ray (1/r, 1/r). In each
weight E, the condition is Σ_a a^j c_{a,E} = 0 for j < m − (E₁ + E₂)/r. The number of rows per point
equals the lattice count of ℏ⁰.

**Arithmetic.** Linear algebra modulo p = 1073741953 ≡ 1 mod 24, a prime in which all square roots used
exist. The field of definition embeds in F_p, so a kernel of dimension 0 mod p is dimension 0 in
characteristic 0.

**Validation.**
- The pullbacks f_i*η of orbifold forms on the two base curves survive the node conditions, as they must
  (they are regular along node curves exactly when the pole order is ≤ m/2). The nodes-only kernel
  contains them: for even m it is ≥ m/2 + 1.
- For m ≤ 8 the result agrees with Theorem 4 of `surfaces/differentials/`: zero on X̃, and zero on
  X_7f minus the nodes.

### 2.2 Results (`hourglass_symdiff.json`)

| m | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| G-invariant forms on H₁ × H₂ | 9 | 32 | 104 | 160 | 376 | 608 | 984 | 1344 | 2024 | 2720 | 3656 | 4576 | 5976 | 7392 |
| kernel, node conditions only | 3 | 0 | 5 | 0 | 8 | 0 | 12 | 0 | 16 | 0 | 21 | — | — | — |
| kernel, quarter points only | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| h⁰(X̃_7f, S^mΩ) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The m ≥ 13 runs imposed only the quarter-point conditions, which already give 0. At a single quarter
point the global forms do not reach the whole local obstruction space: rank 714 of 778 at m = 12, and
1381 of 1493 at m = 15.

**Reading.**
- No symmetric differential of degree ≤ 15 is regular on X̃_7f, nor even on the complement of the node
  curves.
- The forms with arbitrary poles along the sixteen (−4)-curves grow slowly (3, 5, 8, 12, 16, 21 for
  even m). They contain the pullbacks from both isotrivial fibrations.
- This does not decide bigness. A big Ω would show sections only at some m ≫ 15, and the asymptotic
  count (≈ 2.67m³ invariant forms against ≈ 8.93m³ local conditions) predicts none unless the
  conditions are very dependent.
- The bigness route to finiteness on `7f` has **no supporting evidence**.

## 3. Catalogue of known curves of genus ≤ 1 (`curve_catalogue.py`, `curve_catalogue.json`)

**Method.** For a smooth plane curve C of degree ≤ 2, the local table of `exotic/second/REPORT.md` §2.3
gives δ(Y) and the coset sum. It is computed here from the exact equation, with no parametrisation,
so conics over number fields are covered:
- tangencies via the dual conic;
- incidences at crossing points of A;
- inertia masks.

Then H_Y is the span of the masks, K·Y = 2^{r−1}d and Y² = 2g − 2 + 2δ − K·Y.

Node incidence:
- Y·E_p = 2^{r−1} for each kept triple point p on C;
- Y meets 2^{r − dim(H_Y ∩ ⟨e_a, e_b, e_c⟩)} distinct node curves over p.

**Checks** (all pass, 104 census records): r and the Riemann–Hurwitz genus agree with the census, and
Y² by adjunction equals Y² by the orbit formula. The 91 records over Q agree with
`exotic/second/data/negativity.json` in (K·Y, Y², δ).

Entries per surface (genus, K·Y, Y², δ): number of plane curves. Each plane curve has 2^{6−r}
components. Cell lines come from `lines.json`; the `7d` quartic is entered from the referee of
`PART3.md`.

| config | (0,2,−4,0) | (0,4,−6,0) | (0,8,−10,0) | (1,4,−4,0) | (1,8,−8,0) | (1,8,0,4) |
|---|---|---|---|---|---|---|
| 7a | 3 | | | 7 | 3 | |
| 7b | 2 | | | 15 | 4 | |
| 7c | 3 | | | 9 | 1 | |
| 7d | 3 | | 1 | 8 | | |
| 7e | 2 | | | 20 | 5 | |
| 7f | 4 | | | 2 | 4 | |
| 7g | 2 | 1 | | 9 | 1 | **3** |
| 7h | 2 | | | 10 | 5 | **1** |

The table counts census records together with the 25 cell-line lifts. Of these, 3 are
(0,2,−4,0) (the branch lines with n = 3 on `7a`, `7c`, `7f`) and 22 are (1,4,−4,0).

- Every known curve of genus ≤ 1 is negative except the four with Y² = 0.
  - `7h`: 49D² + 226DS − 450Dm + 49S² − 450Sm + 657m² = 0 over Q.
  - `7g`: three census conics over Q(√3), Q(√−2) and Q(√−3), r = 3, all eight components over
    K_{7g} = Q(ζ₂₄).
  - None of the four meets a node curve.
- Smooth rational curves occur with Y² = −4, −6 (`7g`) and −10 (`7d`). Smooth genus-one curves occur
  with Y² = −4 and −8.
- Missing from the catalogue:
  - the `7d` quintic X(X′² + 1)² = 4X′(X′² − 1) (genus-one lifts; singular plane curve);
  - the census quartic of genus one with two cusps;
  - curves from other tracks not in the census, for example `seven/hourglass/`.

## 4. Reproduction

From the repository root with `.venv/bin/python`:

| script | output | time |
|---|---|---|
| `surfaces/invariants/region.py` | `region.json` (thresholds of §1.1–1.2) | 1 min |
| `surfaces/invariants/hourglass_symdiff.py 2 12` | `hourglass_symdiff.json` (§2.2, m ≤ 12) | 2 min |
| `surfaces/invariants/hourglass_symdiff.py 13 15 --quarter-only` | m = 13–15 | 3 min; memory grows like m⁶ |
| `surfaces/invariants/curve_catalogue.py` | `curve_catalogue.json` (§3) | 10 s |

## 5. Statements for Lean

1. The integer thresholds of §1.1: for k ≥ 332 and Y² ≤ −1 the quadratic (α*) form is negative, and
   the Campedelli bound at T_H = 0 (finite arithmetic over Q, with Miyaoka's inequality as a named
   hypothesis).
2. The catalogue identities: for each record, 2g − 2 + 2δ − 2^{r−1}d = 2^r(d² − Σμ_p²) − Σ_cosets Y·gY.

## 6. Next

1. Decide whether the three `7g` curves with Y² = 0 are fibres of genus-5 fibrations, as for `7h`
   (`exotic/second/scripts/case_7h.py` applies).
2. Hourglass beyond m = 15: the dense rank needs about m⁶ memory. A blockwise elimination by torus
   weight would reach m ≈ 25. A proof of non-bigness would need a structural argument. Candidate: the
   quarter-point conditions alone give zero for all m.
3. Catalogue: compute the `7d` quintic and the two-cusp quartic (singular plane curves need the local
   analysis at singular points of C).
4. `PART3.md` Next 1: prove the ratio bounds for all chains and stars.

## References

- Y. Miyaoka, Publ. RIMS 44 (2008) 403–417, Theorem 1.3 and Remarks A, C, G (`literature/MIYAOKA.md`).
- S. S.-Y. Lu, Y. Miyaoka, *Bounding curves in algebraic surfaces by genus and Chern numbers*, Math.
  Res. Lett. 2 (1995) 663–676, Theorem 1 and Corollary 1.
- The repository reports cited in the text: `exotic/second/` (Theorems N, M, F″, Proposition Δ),
  `seven/campedelli/`, `surfaces/differentials/`, `exotic/` and their reviews.
