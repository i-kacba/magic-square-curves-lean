# Independent replay of the outside classification of genus-one curves (Theorem G1E)

**Status: independent replay by an AI agent; no person has read the outside proof or this replay.**

**Verdict — confirmed in all five parts, with no number differing from the outside project's.** Three parts were
recomputed in full with new code: the regularity of the nine forms, the squeeze over the generic line, and the
controls. The other two are written arguments, re-derived on paper: the rank condition, and the passage from the
generic line to all curves. Section 7 lists what was not recomputed.

The replayed result is Theorem G1E of the public repository
[drew2apps/magic-square-of-squares-lean](https://github.com/drew2apps/magic-square-of-squares-lean), tag `v0.8.5`,
commit `3aa8602` (4 December 2026): [`experiments/genus1_classification/G1E.md`](https://github.com/drew2apps/magic-square-of-squares-lean/blob/3aa8602633515b38c057c91e320774ae90605a91/experiments/genus1_classification/G1E.md).
This repository's reading of that proof (statement, method, dependencies) is [`../REPORT.md`](../REPORT.md); this
folder is the rerun it announced. Everything in the outside project is written and reviewed by AI models (Claude).
This replay was also done by an AI model of the same family; it shares no code with the outside project.

**What was taken from the outside project.** Only the tensor file `new24_exact.json`, used as data
([`data/SOURCE.md`](data/SOURCE.md): Apache 2.0, unmodified, sha256 `5f7b4a7c…ff0639f5`). None of its code was run.
Its scripts were read only to learn the data format and the conventions. The scripts here use different
combinations of minors, different primes and a different evaluation scheme. They find the local centres themselves
instead of taking the outside list.

## 1. The statement and the chain of the proof

Plane P² = {(E : α : β)} (E = m, α = S, β = D), chart x = (E − α)/β, y = (E + α)/β. The cell lines are x = 0, ±1;
y = 0, ±1; x + y = 0, ±2. The centre line E = 0 is x + y = 0. The **13 special lines** are the nine cell lines and
α = 0 (y = x), β = 0 (the line at infinity), α = ±β (y = x ± 2). Ṽ is the minimal resolution of the
(ℤ/2)⁸-cover of P² branched on the nine cell lines, the surface of 3×3 magic squares of nine squares.

The nine forms (`pp_1..pp_9` of the file) are η_i = Σ_k A_{i,k} dx^k dy^{24−k} / D¹², with
N_i(x, y, u) = Σ_k A_{i,k} u^{24−k} and u = dy/dx. The rows are N, a = N_x + uN_y and b = N_u, and
Z = {rank (N; a; b) ≤ 2} in the projectivised tangent bundle.

**Theorem G1E (outside).** Over an algebraically closed field k of characteristic 0, every irreducible curve of
geometric genus ≤ 1 on Ṽ maps to a point or to one of the 13 special lines. No degree bound is used.

The proof has five steps:
- **P1.** The η_i are regular on Ṽ.
- **P2.** The tangent lift of the image of a curve of genus ≤ 1 lies in Z.
- **Lemma GL.** Over the generic line L_c: y = c(x − 2) + 5 of the pencil through O = (2, 5), Z lies over the 13
  special points. Three integer combinations M_0, M_1, M_2 of the 3×3 minors give two resultants R₀₁, R₀₂ in u,
  of formal degree 33,086 in x. A lower bound (exact local Newton polygons) and an upper bound (one gcd modulo a
  prime) both equal 27,184.
- **G1E-V.** The passage from the generic line to all curves.
- **P5.** Which special lines carry curves of genus ≤ 1.

## 2. Part 1: the rank argument (P2) — re-derived on paper, correct

Let ν: C̃ → Ṽ be the normalisation of C, with g(C̃) ≤ 1 and image Γ a curve that is neither a cell line nor the
line at infinity. Each ν*η_i is a regular section of ω_C̃^{⊗24}.

- If g = 0, that bundle has degree −48, so ν*η_i = 0.
- If g = 1, ω_C̃ is trivial, so ν*η_i = c_i θ²⁴ with one nowhere-vanishing θ and constants c_i.

Take a dense open set of C̃: image a smooth affine point of Γ off D = 0, C̃ → Γ unramified, x′ ≠ 0. With local
parameter t, N_i(x(t), y(t), u(t)) = c_i λ(t), with one λ ≠ 0 for all i. Differentiating gives
x′a + u′b = (λ′/λ)N. So if c ≠ 0, a lies in the span of N and b, and the rank is at most 2; if c = 0, N = 0.

Z is closed, so the whole tangent lift lies in Z. A vertical Γ is handled in the chart w = 1/u. By Cauchy–Binet,
each M_j = det((N; a; b)C_j) vanishes on Z. **The 3×9 rank condition is a correct necessary condition for genus
≤ 1, and N = 0 is necessary for genus 0.** No property of Γ beyond being a curve is used.

## 3. Part 2: regularity of the nine forms (P1) — recomputed in full

**Method.** The definition is checked directly rather than the outside criterion, which is equivalent. For each of
the 18 divisors where a pole or ramification can occur, an explicit parametrisation x = PX/w^s, y = PY/w^s of its
generic point upstairs is used: w is a uniformiser on the cover, whose base equation is w^e. The divisors are the
nine cell lines (e = 2), the line at infinity (e = 1), and the five affine and three infinite exceptional divisors
over the triple points (e = 2). η is pulled back to the frame (dw, dt), and ord_w of every coefficient is computed
exactly over ℤ with t generic.

**Validation.** Carlson's ω₄, a regular trivial-character 4-differential (see [`../../../carlson/REPORT.md`](../../../carlson/REPORT.md)),
passes with order exactly 0 at all 18 divisors, and so does ω₄⁶ in degree 24. ω₄/ℓ_(1,0) fails on y = 0 and over
(0, 0). (x − 3)·ω₄ fails at infinity.

**Result.** All nine tensors have minimum order **0** at each of the 18 divisors, so all nine are regular and every
bound is attained. The inputs to the degree bookkeeping, read off the data: total degree of A_k ≤ 78 and
y-degree ≤ 64. Three one-coefficient perturbations fail, as they must, with minimum orders −72, −64 and −24.
Tables: [`results/regularity.txt`](results/regularity.txt), [`results/omega4_validation.txt`](results/omega4_validation.txt).

## 4. Part 3: the squeeze — recomputed in full

### 4.1 Upper bound (Lemma S)

R₀ⱼ = Res_u^{(71,71)}(M₀, M_j) is computed modulo p after specialising c. The values are taken at the 2¹⁶-th roots
of unity modulo an NTT prime and interpolated by an inverse NTT; the outside code uses consecutive integers and
Lagrange interpolation. Checks on every run:
- no interpolated coefficient lies above degree 33,086;
- two direct evaluations off the grid agree;
- 12 random pointwise resultants are recomputed as Sylvester determinants;
- formal degree 71 is handled by the Sylvester determinant wherever a leading coefficient vanishes.

The combination matrices C_j are new (seed 8675309, entries in [−25, 25]; a second set with seed 1). The primes
2013265921, 469762049 and 998244353 are not the outside project's.

| line | matrices | primes | deg R₀₁ / R₀₂ | affine gcd + z-power = D_p | non-special part |
|---|---|---|---|---|---|
| pencil c = −2 (y = −2x + 9), the outside reference | seed 8675309 | 2013265921, 469762049 | 30164 / 30164 | 24262 + 2922 = **27184** | 0 |
| pencil c = −2 | seed 1 | 998244353 | 30164 / 30164 | **27184** | 0 |
| pencil c = 13, −57, 277 | seed 8675309 | 998244353 | 30164 / 30164 | **27184** | 0 |
| pencil c = 1001, −4093 | seed 8675309 | 2013265921, 469762049 | 30164 / 30164 | **27184** | 0 |
| y = 7x + 3 (the outside test line) | seed 8675309 | 2013265921 | 30164 / 30164 | **27184** | 0 |

All eleven runs are in [`results/lines.txt`](results/lines.txt).

### 4.2 Lower bounds (Lemmas R, E): exact over ℤ, the same on every line computed

| special point | contents | centres, found from the fibre gcd: 2·covol [Newton chain] | λ₀₁ = λ₀₂ | order of the mod-p gcd |
|---|---|---|---|---|
| x = 0; y = 0; x + y = ±2 (corner cells) | 12 | cell direction: 1105 [(0,47) (23,1) (24,0)] | 2809 | 2809 |
| x = ±1; y = ±1 (edge cells) | 3 | cell direction: 2113 [(0,65) (32,1) (33,0)] | 2539 | 2539 |
| x + y = 0 (centre line) | 3 | u = −1: 2138 [(0,66) (1,63) (29,7) (36,0)]; u = 1: 1 | 2565 | 2565 |
| α = 0 | 0 | u = 1: 291 [(0,19) (1,16) (17,0)]; u = −1: 4 | 295 | 295 |
| α = β; α = −β | 0 | u = 1: 1; direction to the centre of the reflection: 4 | 5 | 5 |
| infinity | 0 | adapted curve t = u − c₁ − c₀ξ: 2922 [(0,55) (2,52) (52,2) (56,0)]; plain centre u = c₁ gives only 2918 | 2922 | 2922 |

Here λ₀ⱼ = 71(c₀ + c_j) + Σ_centres 2·covol. Each centre is a common zero of the two fibre polynomials, found by an
exact gcd over ℚ. The centres found are exactly the outside list, and there are no others: no further common root
and no non-linear gcd factor. On the α = ±β lines the second centre is (5c − 6)/(c − 2), resp. (c + 4)/(8 − 3c).
Every lower bound equals the order of the mod-p gcd at that point, so each bound is sharp.

### 4.3 Generic lower bound over ℚ(c) (Lemma D)

The exact local data at all 13 points were computed for the first **560** good integer slopes of the pencil
(|c| ≤ 285); the first 544 are the outside project's set. At every point and every slope, the following are
identical to their values at c = −2:
- the contents;
- the centres, each identified with its generic formula in c;
- the Newton chain of the union of the two supports at each centre;
- the λ's.

560 exceeds every degree bound of Lemma D: 234 at x = k, 467 at y = k, x + y = k and α = 0, 538 at α = ±β, and
305 at infinity. By Lemma D, the generic supports therefore lie in the reference regions, and the generic lower
bound is **27,184**. With the upper bound at c* = −2 for the same matrices, this is a second, complete instance of
Lemma GL, with combinations of minors different from the outside ones. The outside run used 240 to 544 slopes,
depending on the point. Tables: [`results/sweep_check.txt`](results/sweep_check.txt) and
[`results/sweep_lambdas.csv`](results/sweep_lambdas.csv) (one row per slope).

### 4.4 Bookkeeping

4·2809 + 4·2539 + 2565 + 295 + 5 + 5 + 2922 = **27,184** on both sides. The affine part is 24,262, the point at
infinity 2,922, and deg R₀ⱼ = 33,086 − 2,922 = 30,164. What each side proves:
- **Lower side** (characteristic 0, exact supports, no prime): the gcd G of R₀₁ʰ, R₀₂ʰ over ℚ(c), or over ℚ for one
  rational line, satisfies Σ_s ord_s G ≥ Σ_s min(λ₀₁(s), λ₀₂(s)) = 27,184, the sum over the 13 special points. Over
  ℚ(c) this rests on Lemma D: every local Taylor coefficient is a polynomial in c of bounded degree, so vanishing at
  more integer slopes than that degree means vanishing identically.
- **Upper side** (one specialisation, one prime): deg G ≤ D_p = 27,184, by Gauss's lemma. Nothing is lifted from F_p.
- Together, G is the product of the special factors: over the generic line, Z has no point off the special points.

## 5. Part 4: controls — the certificate is not vacuous

| control | expected | outcome |
|---|---|---|
| **Planted curves.** The nine forms are pulled back by the affine non-symmetry g: x = 2X + Y + 1, y = X − 3Y + 2. The forms g*η_i are regular on the transported surface, whose curves of genus ≤ 1 lie over g⁻¹(centre line), g⁻¹(α = 0) and the line at infinity. The squeeze runs on the line Y = 7X + 3 with the *original* 13 special points. | squeeze fails; the non-special gcd sits at L ∩ g⁻¹(special lines) | **Fails.** The lower bound is 2,918, from infinity only, against D_p = 27,184. The whole affine gcd (24,262) sits at the 12 moved points, with multiplicities 2809 ×4 and 2539 ×4, **2565 at g⁻¹(centre line)**, **295 at g⁻¹(α = 0)**, and 5, 5; nothing is left over. The transported genus-1 and genus-0 curves are found where they lie ([`results/planted_control.txt`](results/planted_control.txt)). |
| **Dropped special point** (bookkeeping on every certified line) | deficit equal to that point's multiplicity | Without the centre point the lower side is 24,619 < 27,184; that missing factor of order 2,565 is where the 16 genus-one curves lie. Without α = 0 it is 26,889 (295). |
| **Restriction of the nine forms** to the curves over each special line: rank over ℚ of the restrictions (h₁..h₉). P2 forces rank 0 over curves of genus 0 and rank ≤ 1 over curves of genus 1. | centre line ≤ 1; α = 0 and β = 0: 0 | Centre line **1** (all nine non-zero and proportional); α = 0 and β = 0 **0**; edge cells 3; corner cells 8; α = ±β 6; two generic lines 9 ([`results/restriction_ranks.txt`](results/restriction_ranks.txt)). |
| Perturbed tensors (P1) | not regular | three perturbations: minimum orders −72, −64, −24 |
| ω₄ and ω₄⁶ (validation of the P1 code) | regular; ω₄/ℓ and (x − 3)ω₄ not regular | as expected |

The restriction ranks also give an independent proof of part of P5. No special line other than the centre line,
α = 0 and β = 0 carries a curve of genus ≤ 1, since the rank is at least 2 there, and the centre line carries no
curve of genus 0.

## 6. Part 5: from the generic line to all curves — re-derived on paper, correct

Let Γ ⊂ P²_k be irreducible, not special, with tangent lift in Z. The gcd over ℚ(c) is also the gcd over k(c) (by
Euclid's algorithm), so Lemma GL holds over k(c). Over the algebraic closure of k(c), L_c meets Γ in a point P.

- If P = O, then x(P) = 2, which is none of the special abscissas s(c): those are the constants 0 and ±1, or
  non-constant in c.
- If P ≠ O lay on a special line l ≠ Γ, then P ∈ Γ ∩ l, a finite set of k-points. The slope c of OP would then lie
  in k ∪ {∞}, contradicting the transcendence of c over k. This also covers the line at infinity, so P is affine.

The lift of Γ onto Γ is proper and dominant, hence onto, also after base change. So some (P, u_P) lies in Z, and
x(P) is a common root of R₀₁, R₀₂ (u_P = ∞ through the formal degree 71). By Lemma GL, x(P) = s(c) for a special
point, so P is special: a contradiction. **Correct.**

## 7. What was not checked

- **Lemmas R, E, S** were re-derived on paper, not machine-checked. Lemma E's inequality
  l(O/(F, G)) ≥ e(J) ≥ 2·covol is standard: a system of parameters in a regular local ring, monotonicity of
  multiplicity, and the lattice-point count.
- **Lemma D**, meaning the c-degree bounds 234/467/538/305 and the commutation of specialisation with local
  expansion, was re-derived by hand and not checked by a symbolic computation in c. The minors have c-degree
  ≤ 3·64 = 192 because the y-degree is ≤ 64 on the data.
- **P5** was not recomputed here. Its table: corner cells genus 17, edge cells 5, centre line 16 curves of genus 1,
  α = 0 and β = 0 (S = 0, D = 0) 64 conics each, α = ±β 16 curves of genus 5 each. It agrees with the
  recomputation of Carlson's Table 1 in this repository's referee report on Carlson's paper
  ([`../../../carlson/REPORT.md`](../../../carlson/REPORT.md); script
  [`../../../carlson/v4_genera.py`](../../../carlson/v4_genera.py), factorisation plus Kani–Rosen). The restriction
  ranks of §5 independently show only which special lines can carry genus ≤ 1.
- Only the pencil through O = (2, 5) and integer slopes were used. No fundamentally different elimination, such as a
  Gröbner basis of (M₀, M₁, M₂), was tried: the scheme is the outside one (pairwise u-resultants of three
  combinations), implemented independently.
- No person has read any of this, the outside proof or this replay.

## 8. Differences from the outside numbers

None. Every number recomputed here equals the outside one:
- contents, chains, the 2·covol values and the λ's (2809, 2539, 2565, 295, 5, 2922), including the plain-centre
  value 2918 at infinity;
- deg R₀ⱼ = 30,164, affine gcd degree 24,262 and D_p = 27,184;
- the value 0 of the regularity test at all 18 divisors.

This holds with other combination matrices (two sets), other primes and other evaluation points, so these numbers
are not artefacts of the outside project's random choices.

Commands, run times and the list of files: [`README.md`](README.md).
