# Babanskyy's prime-support paper (aiXiv:2610.00154): independent re-run and reading

5 December 2026. An AI system working for this project read O. Babanskyy, *Near-miss constructions, interaction
surfaces, and prime-support obstructions for the 3×3 magic square of squares*, aiXiv:2610.00154v1 (3 October 2026),
together with its companion repository (commit `9a26ed5`), and re-ran its computations with code written here, not
derived from the companion repository. No person has read this report and it is not peer reviewed. R1–R4 are the
four results listed for that paper on the aiXiv page of the problem. "A board" below means a 3×3 magic square of
nine distinct positive integer squares, written m + iS + jD (i, j ∈ {−1, 0, 1}).

## 1. Outcome

- **No error was found in the paper.**
- **R1 (no board whose transversal difference is 19-smooth): reproduced.** The whole proof was re-run with
  independent code. One input is imported and was not recomputed: the completeness of the list of 3649 S-unit
  triples for the primes up to 19, which is a theorem of von Känel and Matschke (arXiv:1605.06079). The enumeration
  here, up to c ≤ 10¹⁰, finds exactly these 3649. In the notation m + iS + jD the result says that **S and D each
  have a prime factor ≥ 23**.
- **R2 (exactly 384 classes of (9,7) arrays for the primes up to 19, with the stated least defect): reproduced.**
  Recomputed completely; the set of arrays equals the published atlas, array by array.
- **R3 (a difference with at most three distinct prime divisors supports at most one positive three-term
  progression of squares): proof re-derived** from Aebi's classification, which was read in full, and checked
  exactly for every difference up to 10⁹. The theorem counts distinct primes. In the notation m + iS + jD:
  **S and D each have at least four distinct prime factors.**
- **R4 (two infinite families of arrays with eight square entries and seven equal line sums; the eighth-line
  surface and its quintic): verified symbolically and on many members.** Family (i) is proved for all n by an
  ideal-membership computation and checked exactly for n ≤ 40. For the orbit lift (iv), admissibility was computed
  for the first 400 multiples and the first 25 arrays were built and checked. The quintic has Galois group S₅ at a
  specialisation, hence generically. The surface is the nine-square
  surface in other coordinates (§6).
- What was not checked is listed in §7.

## 2. Statements exactly as proved (with all hypotheses)

**Notation.** Babanskyy's normal form (Thm 1) for an array with exactly seven equal ordinary lines is
`[[A, P+D, E−D], [P−D, E, A+D], [E+D, A−D, P]]`. It consists of three progressions (X−D, X, X+D), X ∈ {A, E, P},
with one common difference D (the "transversal difference"). The failed line is the antidiagonal, and the array is fully magic iff A+P = 2E.

- **Translation to the notation m + iS + jD.** A board m+iS+jD is exactly this form with E = m, {A, P} = {m−S, m+S} and transversal difference D. A clockwise quarter-turn gives the form with the roles of S and D exchanged (paper §3.4; I checked it by hand). So **"transversal difference" means |S| or |D|, either one.** In our grid each step is the common difference of the three rows (or the three columns).
- **R1 (Thm 3(i)).** There is no fully magic 3×3 square of nine distinct positive integer squares whose transversal difference d has supp(d) ⊆ {2,…,19}. Exponents are arbitrary, and the statement covers all squares, primitive or not. Applied in both orientations: *every hypothetical square has a prime ≥ 23 dividing S and a prime ≥ 23 dividing D* (possibly the same prime). It is computer-assisted. The imported input is vKM Theorem A: |Σ(S(8))| = 3649.
- **R2 (Thm 3(ii)(iii)).** Consider (9,7) arrays: nine distinct positive squares with **exactly** seven equal ordinary lines, and supp(|D|) ⊆ S_B. Modulo D₄ and common rational-square scaling there are 3, 45, 384 classes for B = 7, 13, 19. The minimum of η = |A+P−2E|/|D| is 1727/1120 (B = 7). For both B = 13 and B = 19 it is 347984603/9837828000, attained by a unique class with |D| = 9837828000.
- **R3 (Thm 2).** For any positive integer d with **at most three distinct prime divisors** (exponents arbitrary), there is at most one triple r < s < t of positive integers with s²−r² = t²−s² = d. No primitivity is assumed. The bound is sharp: d = 840 = 2³·3·5·7 carries (1,29,41) and (23,37,47). The problem page says "at most three prime factors"; the theorem counts distinct primes.
- **R4(i), retraction family (Thm 4(i)).** Start from (x,y,z) = (3,1,1) and iterate x' = 3x+2z, y' = x, z' = x+z (n ≥ 1 begins at (11,3,4)). The array N_n = [[(xy−z)², (xz+y)², (yz+1)²], [(x+yz)², 4z⁴−z²+1, (xz−y)²], [(xz−1)², (yz−x)², (xy+z)²]] has:
  - eight distinct positive square entries; the **centre** is the unique nonsquare;
  - **rows, columns and the main diagonal** equal to 3(4z⁴+3z²+1);
  - the antidiagonal equal to 3(4z⁴−z²+1), so the defect is 12z²;
  - root gcd 1 for odd n (2 for even n). The entry gcd is 1 for all n.
- **R4(iv), orbit lift (Thm 4(iv)).** Take E: y² = x³−840²x and P = (841,−1189) = 2Q. For each m with 840 < x(mP) < 4225 whose three roots avoid {23,37,47,79,89}, construct the array as follows:
  - scale Bremner's Configuration VI, [[7081, 2209, 3385], [529, 4225, 7921], [5065, 6241, 1369]], by λ²;
  - subtract λ²(4225 − x(mP)) from the antidiagonal (3385, 4225, 5065).

  The result is entry-primitive. Its **antidiagonal** fails, and the unique nonsquare is the **corner 7081·λ²**. Distinct m give inequivalent arrays, and the admissible m have density δ = 1−I_{(840/4225)²}(1/4, 1/2).
- **R4, surface part (Thm 5(ii)).** Three progressions of a common variable difference with s₁²+s₂² = 2s₀², modulo the common scale of the roots, form an irreducible surface Y°. In squared coordinates its map to the cone 2A² = B²+C² has degree 5, given by a quintic with generic Galois group S₅ (degree 40 on the signed cover).

## 3. Data and code (all exact integer or rational arithmetic)

| What | Code | Output |
|---|---|---|
| All coprime a+b=c with abc B-smooth, c ≤ 10¹² (B=7,13) and c ≤ 10¹⁰ (B=19); an independent C enumerator over B-smooth numbers | `code/abc.c` | `out/abc_S{7,13,19}.txt` |
| Triangles by two independent routes (from (k,m,m+k) testing m−k; from (k,m−k,m) testing m+k); midpoint tests; all (9,7) arrays built in the normal form, cleared, D₄-canonical; η | `code/atlas.py` | `out/atlas_S*.json`, `out/atlas_S19.log` |
| Element-by-element comparison with the companion repository (commit 9a26ed5, tarball, read only) | `code/compare.py` | `out/compare.log` |
| R3 sanity check (all triangles with m ≤ 4000, all d ≤ 10⁹); R4(i) Gröbner proof plus n ≤ 40; R4(ii) n ≤ 6; R4(iii); R4(iv) first 400 multiples; δ; quintic and Galois group; controls | `code/r3_r4.sage` | `out/r3_r4.log` |
| PARI ellrank of the side-claim quotients | `code/ranks.gp` | `out/ranks.log` |
| Least possible step combining R1, R3 and the three-progression condition | `code/stepfloor.py` | `out/stepfloor.log` |

**Rerunning** (from this folder; one core; the outputs to compare with are in `out/`).

| Command | Checks | Compare with |
|---|---|---|
| `cc -O2 -o abc code/abc.c`, then `./abc 7 1000000000000`, `./abc 13 1000000000000`, `./abc 19 10000000000` | the S-unit triples | `out/abc_S7.txt`, `out/abc_S13.txt`, `out/abc_S19.txt` |
| `python3 -I code/atlas.py 19 out/abc_S19.txt atlas.json` (also 7 and 13) | triangles, midpoint tests, the (9,7) arrays and η | `out/atlas_S19.json`, `out/atlas_S19.log` |
| `python3 -I code/compare.py out/abc_S19.txt out/atlas_S19.json DIR`, with DIR the folder `certificates/smooth_support` of the companion repository at commit `9a26ed5` | equality with the published files, element by element | `out/compare.log` |
| `sage code/r3_r4.sage` | R3 to 10⁹, the families of R4, the quintic, the controls | `out/r3_r4.log` |
| `gp -q code/ranks.gp` | the ranks of the side claims | `out/ranks.log` |
| `python3 -I code/stepfloor.py CSV`, with CSV the file `squares/classes/census-20000.csv` of [effective-heights-lean](https://github.com/i-kacba/effective-heights-lean) | the least possible step (§6) | `out/stepfloor.log` |

The companion repository, the paper and the other sources are not copied here.

**Validation before trusting S₁₉.**
- S₇ gives exactly 63 triples (max c = 4375) and S₁₃ gives exactly 545 (max c = 1771561 = 11⁶). These are de Weger's and vKM's totals.
- The S₇ atlas reproduces Houston's triple (2,58,82), (46,74,94), (97,113,127) at d = 3360, and η = 1727/1120.

**Sources read.**
- The full TeX source (18 sections, 34 pp.) and the repository docs (`SMOOTH_SUPPORT.md` and others).
- Aebi, *Pythagorean triples and Catalan's equation*, Elem. Math. 81 (2026) 71–72 (online 10 Jul 2025), full text.
- vKM arXiv:1605.06079v1 p. 7, Theorem A and the definition of Σ(S), plus their data page.
- Brown, MathPages kmath417.

## 4. Evidence

**R1/R2 rebuild, compared with the paper (every entry equal).**

| B | ABC triples (here) | max c | triangles | sf classes | midpoint pairs | hits | same-class triples | (9,7)/D₄ | η_min |
|---|---|---|---|---|---|---|---|---|---|
| 7 | 63 | 4375 | 12 | 9 | 4 | 0 | 1 | 3 | 1727/1120 |
| 13 | 545 | 1771561 | 62 | 39 | 36 | 0 | 15 | 45 | 347984603/9837828000 |
| 19 | **3649** | 1375325568 | 232 | 133 | 180 | **0** | 128 | **384** | 347984603/9837828000 (unique, n = 330, triangles (8,3), (147,22), (27,22)) |

- The S₁₉ triple set computed here equals their `abc_S19.json`, and the 232 triangles computed here equal theirs.
- All 384 published arrays are genuine (9,7) arrays, and after D₄ canonicalisation the set equals the one computed here.
- The minimal array has |D| = 9837828000, M = 52366885489, F = 52714870092. It is the same D₄ class as in the paper.

**Completeness.**
- The enumeration here to c ≤ 10¹⁰ finds exactly vKM's 3649 for the first 8 primes. This total is also on vKM's data page and, per vKM, equals the Gross–Vojta lower-bound table.
- R1 therefore depends only on vKM's published upper-bound theorem.
- One caution: the arXiv v1 table that the paper cites has a placeholder "1234567" at n = 16 (the data page gives 1663449). The n = 8 entry is unaffected.

**R3.**
- The only primitive triangles whose area has ≤ 3 distinct primes are the seven with (m,k) = (2,1), (3,2), (4,1), (4,3), (5,4), (8,1), (9,8). Their areas are 6, 30, 60, 84, 180, 504, 1224, with squarefree parts 6, 30, 15, 21, 5, 14, 34, all distinct. This agrees with Aebi plus his remark, and with an independent derivation: four pairwise coprime factors force k = 1 or m−k = 1, and then 2^α ± 1 = 3^β.
- Proof of R3: d = 4·A·g² with A the area of the primitive triangle. So sf(d/4) = sf(A) determines the triangle, which determines g and then the roots.
- Exact sanity check over d ≤ 10⁹:
  - 4245 differences carry ≥ 2 progressions, and **none** of them has ω ≤ 3. The least is 840.
  - The least d carrying **three** progressions is 3360 = 2⁵·3·5·7 (Houston). The minimum of ω over such d is 4.

**R4.**
- Family (i), **proof for all n**: the orbit lies on the conic x = y+2z, y²+2yz−2z² = 1. The recurrence preserves both equations identically. Modulo them, the paper's two square identities hold, the seven line sums equal 3(4z⁴+3z²+1), and the antidiagonal equals 3(4z⁴−z²+1). This was checked by ideal membership in Sage.
- Family (i) exactly for n ≤ 40: eight distinct positive squares, nonsquare centre, defect 12z², and root gcd 1 for odd n.
- Least shifts by the factor-pair classification: 9, 1350, 18816, 262086, 3650400, 50843526 for n = 1…6. These equal 9 and then 6z².
- Bridge: the completions of (23,37,47) are exactly (79,65,89) and the tautological one. The array [[7081,2209,1], [529,841,7921], [1681,6241,1369]] has seven sums 9291, antidiagonal 2523, and 7081 is the unique nonsquare.
- Orbit lift: 263 of the first 400 multiples are admissible (0.6575). The first 25 lifts were built; all are (8,7), entry-primitive, with distinct centres.
- δ = 0.658527149827121308 by quadrature and also by the incomplete beta function. It agrees with the paper to 18 digits.
- Quintic: at (A,B,C) = (5,1,7) it is −r⁵+49r⁴+2r³−123r²+625r+24 with discriminant −24364389070416096000. It is irreducible mod 7, factors as [1,1,1,2] mod 29, and PARI polgalois gives **S5**.
- The reconstruction s = (b−ar)/(1−r²), w = (a−br)/(1−r²) satisfies c = sw+r exactly when Q(r) = 0.

**Side claims, PARI ellrank, unconditional.**
- The quotients behind the closed fibre x₀ = 841, the Bremner shadow (conductor 345345) and the double-balanced central four-prime branch all have rank [0,0] and torsion (Z/2)².
- E₈₄₀ has rank exactly 2. Q = (1960,78400) and R = (1176,28224) are independent, with 2Q = (841,−1189) and 2R = (1369,−39997).

## 5. Controls

- **Board over Q(√17, √321), (m,S,D) = (425,304,104).**
  - The entries are 17, 121, 225; 321, 425, 529; 625, 729, 833. All are squares in K; six are squares in Q.
  - S = 2⁴·19 and D = 2³·13 have ω = 2, are 19-smooth, and each carries three K-progressions.
  - So the K-analogues of R1 and R3 are **false**, as they must be. Both use arithmetic of ℤ: the unique Euclid parametrisation of primitive triangles over ℤ, S-units of ℚ, and Catalan for 2^α ± 1 = 3^β.
  - Neither result is a geometric statement, so the control is respected.
- **Bremner, (425², −41496, 138600).**
  - D = 138600 = 2³3²5²·7·11 has ω = 5 and is 11-smooth. It carries the two full progressions (205,425,565) and (23,373,527), consistent with R3. Both sit in class n = 154 of the S₁₉ atlas computed here, which holds the triangles (9,2), (18,7), (88,81), (352,9) with normalised centres 425²/225 and 373²/225.
  - The third D-progression (289², 222121, 360721) is not all squares. Consistently, the midpoint test has no hit.
  - |S| = 41496 = 2³·3·7·13·19 (ω = 5) carries the single full progression (23², 205², 289²), class 10374.
  - Bremner's square has a 19-smooth step (D). That is consistent with R1 only because two of its entries are not squares, and so it is.

## 6. Consequences in the notation m + iS + jD

**R3: ω(S) ≥ 4 and ω(D) ≥ 4.** Each step is the common difference of the three rows (or columns); two progressions already suffice. Combinations:

- **With 24 | S, D:** each step is 2^a·3^b times at least two further distinct primes.
- **With R1:** at least one of those further primes is ≥ 23. Only S and D are constrained; S ± D carry one progression each and are untouched.
- **With the squarefree floors 1254 and 34: no change to the floors.** R3 counts distinct primes of the step, not of its class. Any class of positive rank contains steps that carry three progressions and have any prescribed extra prime in the square part.
- **Not implied by the rank conditions on the step classes (aiXiv:2612.02222), and not implying them.** The class floor 34 allows the step 1224 = 2³·3²·17 (ω = 3), which R3 excludes. R3 allows the step 24·5²·7² (ω = 4, class 6, rank 0), which the rank floor excludes.
- **Least possible step.** `stepfloor.py` is exact and complete for d ≤ 10⁹. A step must carry three progressions, which alone gives d ≥ 3360. Adding R1 gives d ≥ **1,145,760** = 2⁵·3·5·7·11·31 (class 71610, rank not in the census of `effective-heights-lean`).
  - With a certified rank ≥ 2 class: d ≥ 1,777,440 = 2⁵·3·5·7·23² (class 210).
  - With a certified rank ≥ 3 class ≤ 20000: no d ≤ 10⁹ at all. The least without R1 is 4,514,400 = 2⁵3³5²·11·19 (class 1254), which is 19-smooth and so excluded by R1.
- **The eighth-line surface of R4 is the nine-square surface V in other coordinates.** From (R,S,W,A,B,C) and the
  scale L the nine roots are recovered (the paper's root map), and the scale is exactly the projective factor. So
  its irreducibility is the known irreducibility of V.
- The (8,7) arrays of R4 have only seven equal lines. They are a different object from fully magic squares with
  seven or eight square entries, which the searches of this repository concern.

## 7. What I did not check

- The vKM computation itself; the count 3649 is imported.
- The CGF and ESS theorems (imported by Babanskyy).
- Cowan's equidistribution theorem; I checked only the empirical fraction and δ.
- The paper's own irreducibility argument for Y° (I used birationality with V instead).
- The Magma-certified rational-point lists:
  - the outer core-6 genus-two curve;
  - the area-30/60 Selmer sets.
- The four-prime frontier propositions and the endpoint/Legendre table.
- Appendix A census (heights 46 and 47).
- The dossiers (residual cover over Q(√218), odd lift, degree-90 S-class).
- The least-shift proof for n ≥ 7, which I read but checked only for n ≤ 6.
- For B = 7 and 13, I compared counts and η with the paper, not file by file.
- Whether Brown's page predates other sources for the three-split-prime statement.
