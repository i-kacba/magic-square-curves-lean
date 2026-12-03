# Seven-square quotients, part 4 (wind-down report): exact Corollary 18, sections of all 19 quotient fibrations, Theorem L in the normal form

Continuation of `PART3.md` (refereed: `reviews/quotients-part3/REPORT.md`). Status labels: *written proof*, *computer algebra* (exact), *numerics*. Everything new here is unrefereed. Written during the wind-down: no new searches were started after it was announced.

## 0. Outcome

1. **Corollary 18 is exact** in all five cases, together with the exclusion of Bremner's point from the two rank-one bisection families. Reduction onto the 3-part of E(F_l) at l = 11, 53 (cases 1, 3, 4) and l = 19, 43, 113 (cases 2, 5) gives F_3-rows of full rank (section 1). The PART3 referee gave independent certificates of the same kind, and both agree. *(Computer algebra, exact.)*
2. **PART3 corrected** as the referee asked:
   - Theorem 17 is a statement about the Jacobians; in case 4 the genus-one fibration has no real section.
   - Corollary 18's proof goes through the map D -> E.
   - The scope of the exclusion is the listed multiples only.
   - Two field generators suffice at a third Q4 crossing.
3. **Sections of the fibrations of all 19 degree-four seven-line K3 quotients, both pencils (Theorem 20; 33 of 38 fibrations computed, table in section 2).** The script works in the normal forms of PART3 Proposition 19 and tests the three square conditions for a point to come from the genus-one model, so case 4's problem is handled. Results:
   - Geometric ranks are 0 to 4.
   - **The only sections over Q with lifts of genus <= 1 found are:**
     - degenerate sections (b = 2, over S = 0, D = 0 or S = -D);
     - one line through a Q4 crossing on `7c`, with constant class -2;
     - two sections on `7h`, which miss the 2-adic disc;
     - **two non-degenerate sections on `7e` with genus-one lifts through the all-equal point.** Their Jacobian has conductor 24 and rank 0, so they carry no board.
   - Some rows are incomplete or have known gaps; see section 2.4.
4. **Theorem L in the normal form (section 3).**
   - The centre (1 : 0 : 0) is (P, Q) = (1, 1), i.e. (p, q) = (±1, ±1), in every one of the 19 normal forms.
   - The 3-adic disc is always p, q ∈ Z_3^×.
   - The 2-adic disc is p, q ∈ Z_2^× in 9 forms and an explicit smaller set (p or q ≡ ±1 mod 8, etc.) in the other 10.
5. **No candidate board.** The `7e` curves are of the aimed type (through the disc centre, trivial classes, genus one) but have finitely many rational points.

## 1. Corollary 18, exact certificates

`sage sevenline_mw.sage CASE exact` (output `sevenline_mw_exact.out`). Bremner's fibre is the same curve in cases 1, 3, 4 and in cases 2, 5. The rational torsion has order 4, a 2-group, so q = 3 projections suffice. An integral relation among the points, modulo torsion, could be made primitive modulo 3, and it would vanish in every row.

| cases | points | l: #E(F_l), row (discrete logs in the 3-part) | F_3-rank |
|---|---|---|---|
| 1, 3, 4 | R_D(w0), R0 | 11: 12, [1, 1]; 53: 60, [0, 1] | 2 |
| 2 | R_D(w0), R0, P(w0) | 19: 24, [1, 2, 1]; 43: 48, [1, 1, 0]; 113: 120, [1, 0, 1] | 3 |
| 5 | R_D(w0), R0, P(w0) | 19: 24, [1, 2, 2]; 43: 48, [1, 1, 0]; 113: 120, [1, 0, 2] | 3 |

Here P(w0) is the specialisation of the rank-one twist point used for the bisections over the conic z^2 = δ(w) (`PART3.md` §2). With Theorem 17 and the trace argument this gives two results:
- Bremner's point lies on no section of any of the five fibrations, over any number field.
- It lies on no bisection over the two g1-conics, i.e. no section over Q(C1).

## 2. Theorem 20: the fibrations of all 19 quotients

### 2.1 Method

`nf_mw.sage IDX PENCIL` uses `normal_forms.json`, which `normal_forms.py` writes. The normal form has square conditions P, Q, γ(P), δ(Q), ε1, ε2, and Y = {P, Q, ε1, ε2 squares}.
- **Pencil 1** has base p (P = p^2) and fibre D_p: q^2 = T = Q, r^2 = ε1 = A1 T + B1, s^2 = ε2 = A2 T + B2. The Jacobian is E: y^2 = x(x + B1A2)(x + A1B2). Pencil 2 exchanges P and Q.
- **Kodaira types** come from the valuations of the three roots (full 2-torsion). The Euler number is checked to be 24, and the geometric rank is ρ(Y) - 2 - Σ(m_v - 1).
- **Ranks of E^(d)(Q(p))**, for d in the splitting field's square classes (⟨-1, 2, 3⟩; ⟨-1, 2⟩ for `7a`; ⟨-1, 3⟩ for `7f`, Theorem F refereed):
  - upper bounds from PARI 2-descent at Gusić-Tadić-certified fibres;
  - lower bounds from points found in a 2-descent-shaped search, made independent by heights at a certified fibre.
  - "complete" means the found ranks add up to the geometric rank.
- **Generators** of E(Q(p)) are saturated at two certified fibres.
- **Sections of the genus-one model D** are the points whose x, x + B1A2, x + A1B2 have the square classes of A1A2, A2, A1. The script looks for such a point in every class of E(Q(p))/2E(Q(p)) represented by 2-torsion and generators. It then lists R0 + 2(Σ m_i G_i) for |m| <= 3 (rank 1) or |m_i| <= 2 (rank >= 2).
- **Lift test.** b = number of odd points of γ(p^2) and δ(T(R)) on P^1_p (Lemma 6).
- **Degeneracy** is tested against the 17 lines.
- **Theorem L disc test.** For each listed section, does it have a point in the 2-adic or 3-adic ball? This is a residue-class refinement over P^1(Q_l), with valuations exact below the current precision.

### 2.2 Table

Columns:
- **rank E(Q(p))**: the rank found, with the specialisation upper bound in brackets when it differs.
- **other twists**: the twists d ≠ 1 with a positive rank or upper bound (d: rank found, with the bound when it differs).
- **sat**: the saturation index of the found generators of E(Q(p)) at a certified fibre (2 = the found points are not saturated there).
- **sections of D over Q**: as computed.

| config | M | pencil | ρ(Y) | Σ(m_v - 1) | geometric rank | rank E(Q(p)) | other twists (d: rank) | status | sat | sections of D over Q |
|---|---|---:|---:|---:|---:|---|---|---|---:|---|
| 7a | m | 1 | 20 | 16 | 2 | 2 | 2:0(<=1) | complete | 2 | D has no section over Q(p) |
| 7a | m | 2 | 20 | 16 | 2 | 2 | 2:0(<=1) | complete | 2 | D has no section over Q(p) |
| 7a | m+D | 2 | 20 | 18 | 0 | 0 | - | complete | - | rank 0: sections of D over Q are degenerate |
| 7a | m-S+D | 1 | 19 | 16 | 1 | 0 (<= 1) | - | incomplete | - | rank 0: sections of D over Q are degenerate |
| 7a | m-S+D | 2 | 19 | 16 | 1 | 0 | 2:1 | complete | - | rank 0: sections of D over Q are degenerate |
| 7b | m+S-D | 1 | 19 | 16 | 1 | 1 | -1:0(<=1), 2:0(<=1) | complete | 1 | min b (non-degenerate) 6 over 4; b<=4: b=2 [[0, 0, 1]] 2-disc True |
| 7b | m+S-D | 2 | 19 | 15 | 2 | 1 | 2:1, 6:0(<=1) | complete | 1 | min b (non-degenerate) 18 over 4; b<=4: b=2 [[0, 1, 0]] 2-disc True |
| 7b | m | 1 | 18 | 14 | 2 | 1 (<= 2) | 2:0(<=1), -2:1, -6:0(<=1) | complete | 1 | min b (non-degenerate) 10 over 4; b<=4: b=2 [[0, 0, 1]] 2-disc True |
| 7b | m | 2 | 18 | 15 | 1 | 0 | -1:1, -3:0(<=1), -6:0(<=1) | complete | - | rank 0: sections of D over Q are degenerate |
| 7b | m-D | 1 | 19 | 16 | 1 | 1 | - | complete | 1 | min b (non-degenerate) 6 over 4; b<=4: b=2 [[0, 0, 1]] 2-disc True |
| 7b | m-S-D | 1 | 20 | 16 | 2 | 1 | -1:1(<=2) | complete | 1 | D has no section over Q(p) |
| 7b | m-S-D | 2 | 20 | 14 | 4 | 2 (<= 3) | -1:1, -2:1, -3:0(<=1) | complete | 2 | D has no section over Q(p) |
| 7b | m+S+D | 1 | 18 | 14 | 2 | 1 | -2:1, 3:0(<=1), -6:0(<=1) | complete | 1 | min b (non-degenerate) 10 over 4; b<=4: b=2 [[0, 0, 1]] 2-disc True |
| 7b | m+S+D | 2 | 18 | 15 | 1 | 0 | -1:0(<=1), 2:1, -6:0(<=1) | complete | - | rank 0: sections of D over Q are degenerate |
| 7c | m-S+D | 2 | 19 | 17 | 0 | 0 | - | complete | - | rank 0: sections of D over Q are degenerate |
| 7c | m | 1 | 19 | 17 | 0 | 0 | 3:0(<=1), -3:0(<=1) | complete | - | rank 0: sections of D over Q are degenerate |
| 7c | m | 2 | 19 | 14 | 3 | 0 | -1:1, -2:1, 3:1(<=2), -6:0(<=1) | complete | - | rank 0: sections of D over Q are degenerate |
| 7c | m+S+D | 1 | 20 | 17 | 1 | 1 | - | complete | 1 | min b (non-degenerate) 14 over 4; b<=4: b=2 [[0, 1, 0]] 2-disc True |
| 7c | m+S+D | 2 | 20 | 17 | 1 | 1 | 3:0(<=1) | complete | 1 | min b (non-degenerate) 2 over 4; b<=4: b=2 none 2-disc False |
| 7d | m | 1 | 19 | 17 | 0 | 0 | 6:0(<=1) | complete | - | rank 0: sections of D over Q are degenerate |
| 7d | m | 2 | 19 | 14 | 3 | 1 | -1:1, -3:1, -6:0(<=1) | complete | 1 | min b (non-degenerate) 18 over 4; b<=4: b=2 [[0, 1, 0]] 2-disc True |
| 7d | m+S | 1 | 19 | 17 | 0 | 0 | 6:0(<=1) | complete | - | rank 0: sections of D over Q are degenerate |
| 7d | m+S | 2 | 19 | 14 | 3 | 0 (<= 1) | 2:1, 3:0(<=1) | incomplete | - | rank 0: sections of D over Q are degenerate |
| 7e | m | 1 | 18 | 15 | 1 | 1 | -1:0(<=1) | complete | 1 | D has no section over Q(p) |
| 7e | m+S | 1 | 20 | 15 | 3 | 2 (<= 3) | 2:1 | complete | 1 | min b (non-degenerate) 4 over 15; b<=4: b=2 [[0, 0, 1]] 2-disc True; b=4 none 2-disc True; b=4 none 2-disc True |
| 7e | m+S-D | 1 | 19 | 13 | 4 | 1 | 2:1, 3:2(<=3) | complete | 1 | min b (non-degenerate) 18 over 4; b<=4: b=2 [[0, 0, 1]] 2-disc True |
| 7e | m+S-D | 2 | 19 | 15 | 2 | 1 | 3:1 | complete | 1 | D has no section over Q(p) |
| 7f | m | 1 | 20 | 16 | 2 | 1 | 3:1 | complete | 1 | min b (non-degenerate) 14 over 4; b<=4: b=2 [[0, 1, -1]] 2-disc True |
| 7f | m | 2 | 20 | 16 | 2 | 1 | 3:1 | complete | 1 | min b (non-degenerate) 14 over 4; b<=4: b=2 [[0, 1, 0]] 2-disc True |
| 7g | m+S+D | 1 | 18 | 14 | 2 | 1 | -1:0(<=1), 2:0(<=1), -3:0(<=1), -6:0(<=1) | incomplete | 1 | min b (non-degenerate) 18 over 4; b<=4: b=2 [[0, 0, 1]] 2-disc True |
| 7g | m+S+D | 2 | 18 | 15 | 1 | 1 | -1:0(<=1), 3:0(<=1), -6:0(<=1) | complete | 1 | min b (non-degenerate) 6 over 4; b<=4: b=2 [[0, 1, 0]] 2-disc True |
| 7h | m+S+D | 1 | 20 | 14 | 4 | 2 | -1:1, 3:1(<=2) | complete | 1 | min b (non-degenerate) 4 over 17; b<=4: b=2 [[0, 0, 1]] 2-disc True; b=4 none 2-disc False; b=4 none 2-disc False |
| 7h | m+S+D | 2 | 20 | 14 | 4 | 2 | -1:1, 3:1(<=2) | complete | 1 | min b (non-degenerate) 4 over 17; b<=4: b=2 [[0, 1, 0]] 2-disc True; b=4 none 2-disc False; b=4 none 2-disc False |

Rows not computed (Sage start-up failures, see 2.4; `normal_forms.json` index, pencil): `7a` M = m+D pencil 1 (1, 1); `7b` M = m-D pencil 2 (5, 2); `7c` M = m-S+D pencil 1 (8, 1); `7e` M = m pencil 2 (13, 2); `7e` M = m+S pencil 2 (14, 2). Computed: 33 of 38. In the "sections" column, `b=2 [[0, 0, 1]]` means b = 2 on the degenerate line D = 0 (coefficients of (m, S, D)), and "2-disc" says whether the section meets the 2-adic disc.

### 2.3 Theorem 20

**Theorem 20 (sections of the 38 fibrations).** *For each fibration marked "complete" in the table, the geometric rank and its splitting into twists E^(d)(Q(p)) are as listed. For the genus-one model D over Q, each such fibration falls into one of three kinds:*
- *(i) D has no section (rows "D has no section", except the saturation-index-2 rows of 2.4);*
- *(ii) E(Q(p)) is torsion, and every section of D lies over a 2-torsion point and hence over a degenerate line (rows "rank 0"; see the caveat in 2.4);*
- *(iii) the sections form one coset R0 + 2E(Q(p)).*

*Among the listed members of these cosets, the lifts of genus <= 1 (b <= 4) are exactly:*
- *degenerate sections over S = 0, D = 0 or S = -D, with b = 2;*
- *on `7c` (M = m+S+D, pencil 2), the line P = 4 through the Q4 crossing P1 (b = 2). It is a fibre of the other pencil; γ = -2 is constant on it and D/m never lies in 8Z_2, so it carries no board.*
- *on `7h` (M = m+S+D, both pencils), two sections with b = 4 that do not meet the 2-adic disc, so they carry no board (Theorem L).*
- *on `7e` (M = m+S, pencil 1), the sections R0 - 2G1 and R0 - 2G1 + 2G2, with T = Q = ((p ± 3)/(3p ± 5))^2 (lower signs for the second). Both meet both discs and lift to genus-one curves over Q (y^2 = (5/2)(a^2 - a + 1/2)(a^2 - (2/5)a + 1/5) and y^2 = 4(a^2 + 2a + 2)(a^2 + 2a + 5) after parametrising t1^2 = 2 - p^2). Their common Jacobian y^2 = x^3 - x^2 - 24x - 36 has conductor 24, rank exactly 0 (PARI bounds 0..0) and torsion of order 4. All their rational points lie over p = ±1, the all-equal point (1 : 0 : 0), so they carry no non-degenerate board (`nf_7e_genus_one.sage`, `nf_7e_genus_one.out`).*

*(Computer algebra: PARI rank bounds, mwrank saturation and exact factorisations. Unrefereed. The scope is the listed multiples, as in Theorem 17. ρ(Y) = ρ of the |T| = 6 character is a written argument.)*

So over Q, sections of the 38 fibrations give no board within the tested heights. The `7e` pair shows that aiming at the disc centre does produce non-degenerate genus-one curves with trivial classes; on these two the obstruction is that the Jacobian has rank 0, not a local one.

### 2.4 Known gaps of section 2

- **Rows marked "incomplete".** The found twist ranks add up to less than the geometric rank, so a generator is missing (search box too small). A section of D in the missing direction is not excluded. In particular, where the rank of E(Q(p)) reads "0 (<= 1)" (`7a` M = m-S+D pencil 1, `7d` M = m+S pencil 2), the entry "rank 0: sections of D over Q are degenerate" is not proved: the rank over Q may be 1.
- **Saturation index 2** (`7a` M = m, both pencils; `7b` M = m-S-D, pencil 2). The found generators span a subgroup of index 2 at a certified fibre, so E(Q(p))/2E(Q(p)) was not fully represented. There the entry "D has no section over Q(p)" is not proved.
- **Torsion of order 8.** `7c` (M = m+S+D) and `7f` have E(Q(p))_tors = Z/2 x Z/4. The coset search used 2-torsion representatives only, so the class of the 4-torsion point in E/2E was not tested. In rank-0 rows the torsion was not printed, so case (ii) of Theorem 20 assumes (Z/2)^2 there.
- **Three-Q4 quotients** (`7a` M = m, `7c` M = m+S+D, `7f`). Only the two pencils of the normal form were run, not the pencil at the third crossing.
- **Failed runs.** Several runs died at Sage start-up with "Interrupted system call" (a transient failure; a foreground retry works). Their reruns are listed in section 5; rows without data are marked there.

## 3. Theorem L and the rational-branch condition in the normal form

Write P = a1/a2 and Q = b1/b2 (ratios of the cells through the Q4 crossings P1, P2), and P = p^2, Q = q^2 on Y.

- **The centre.** At (1 : 0 : 0) all cells are equal, so the centre is (P, Q) = (1, 1) in every one of the 19 normal forms. On Y it is (p, q) = (±1, ±1); in the conic-parametrised model of `7b` case 1 it is a ∈ {-1, 0, 1, ∞}, b ∈ {2, 0, 1, ∞}. It lies on the fibres P = 1 and Q = 1. These are the lines through P1 (resp. P2) and (1 : 0 : 0), and each is one of S = 0, D = 0, S = ±D, since every triple point lies on one of those four lines. So the centre lies on two degenerate fibres, which are singular fibres of both fibrations.
- **The discs.** Near the centre, P - 1 = L_P(s, d)/a2 and Q - 1 = L_Q(s, d)/b2 with (s, d) = (S/m, D/m). Here L is the integer matrix of differences of the cell indices, and det L ∈ {±1, ±2, ±4, ±8} (`normal_forms.txt`).
  - **3-adic disc:** det L is prime to 3, so (s, d) ↦ (P, Q) maps (3Z_3)^2 bijectively onto (1 + 3Z_3)^2. **The 3-adic disc is P, Q ∈ 1 + 3Z_3, i.e. p, q ∈ Z_3^×, in all 19 forms.**
  - **2-adic disc:** it always lies inside (1 + 8Z_2)^2, i.e. p, q ∈ Z_2^×, with equality exactly when det L is odd. Equality holds for `7a` (M = m-S+D), `7b` (M = m+S-D, m-S-D, m+S+D), `7c` (M = m-S+D, m+S+D), `7e` (M = m+S-D), `7g` and `7h`. In the other forms, write P = 1 + 8x, Q = 1 + 8y; x even means p ≡ ±1 mod 8:
    - x even: `7a` (M = m+D), `7b` (M = m-D);
    - y even: `7d` (M = m+S), `7e` (M = m+S);
    - x and y even: `7b` (M = m), `7d` (M = m), `7e` (M = m), `7f`;
    - x, y even with x ≡ y mod 4: `7a` (M = m), `7c` (M = m).
    These are exact residue-class computations of the ball condition (`normal_forms.py`, function `disc2`).
- **Fibres meeting the discs.** The fibre over p meets the 3-adic disc iff p ∈ Z_3^×. It meets the 2-adic disc iff p ∈ Z_2^×, or p ≡ ±1 mod 8 where the base coordinate carries a parity condition (x even for pencil 1, y even for pencil 2). For the five fibrations of `7b` (pencil 1) this is p ∈ Z_2^× in cases 1, 4, 5 and p ≡ ±1 mod 8 in cases 2, 3. Nearly every fibre meets both discs, so the filter acts on curves inside fibres, not on fibres.
- **Rational-branch condition.** A curve with a smooth Q-rational branch through the centre has Q_2- and Q_3-points in both balls, and its classes are trivial there (Proposition L3 of the marks report). In the normal form this is a curve through (p, q) = (±1, ±1) with a smooth rational branch, e.g. a section of a fibration taking the value q = ±1 at p = ±1. The degenerate sections (q ≡ 1) and the `7e` genus-one pair are of this kind. A curve missing either disc, such as 3R_D on `7b` case 1 and the `7h` pair, carries no board.

## 4. Changes to `PART3.md`

Applied as the referee asked (`reviews/quotients-part3/REPORT.md`):
- In case 4 the smooth fibre over w = 1/2 has no real point, so the genus-one fibration has no real section. Theorem 17 is restated for the Jacobians, with the image condition by three square classes.
- Corollary 18's proof moves a hypothetical section to the Jacobian before taking the trace.
- The numerical determinants are replaced by the exact certificates of section 1.
- The case-4 branch numbers are stated as lifts of image curves on the cubic model.
- The exclusion is stated for the listed multiples only.
- Two field generators suffice at a third Q4 crossing.

## 5. State for resumption

**Complete:**
- Corollary 18 and the bisection exclusion, exact (section 1);
- normal forms, Picard numbers and both discs for all 19 quotients (`normal_forms.py`, outputs `normal_forms.txt`, `normal_forms.json`);
- the fibration analysis of section 2 for every row in the table;
- the `7e` genus-one pair (`nf_7e_genus_one.sage`).

**Half-done, with exact pointers:**
- **Five missing fibration runs** (listed below the table in 2.2). Rerun with `(cd surfaces/quotients && sage nf_mw.sage IDX PENCIL)` for (IDX, PENCIL) = (1, 1), (5, 2), (8, 1), (13, 2), (14, 2). Each run takes 1 to 4 minutes; the failures were transient Sage start-up errors under load.
- **Corollary 18 for the second pencil of `7b`** (prepared, not run): `(cd surfaces/quotients && sage nf_mw.sage IDX 2 bremner)` for IDX = 3..7. It prints an exact independence certificate of Bremner's point from the generators of E(Q(p)) on its fibre.
- **The seven undecided bisection twists** (prepared, not run): `(cd surfaces/quotients && sage sevenline_mw.sage CASE sections deep)` for CASE = 2..5. It tries 40 certified fibres and a larger search.
- **Census of curves through the disc centre** (prepared, smoke-tested only): `(cd surfaces/quotients && python normal_form_center.py {deg1,deg2b,deg2a} BOUND PART NPARTS)`. It covers graphs through (a, b) = (0, 0) in the `7b` model; the sign automorphisms make that centre point representative of all 16.
- **Gaps of section 2.4:** saturation-index-2 rows (saturate, then redo the coset search); 4-torsion classes; the third pencil of the three-Q4 quotients; incomplete rows.

**What I would do next, and why:**
1. **Follow the `7e` pair.** It is the first non-degenerate genus-one curve through the all-equal point with trivial classes that this track has found. It came out of a rank-3 fibration with an extra generator over Q(√2). Next:
   - list all D-sections of that fibration through the centre (p, q) = (±1, ±1) up to a larger height;
   - check which have b <= 4;
   - compute their Jacobians.
   A positive-rank one would be the prize.
2. **Run the prepared centre census and the second-pencil certificates.** Both are cheap.
3. **Close the gaps of 2.4,** then submit Theorem 20 to a referee.

**How to rerun everything:** run the commands of `PART3.md` §9 and the table above from `surfaces/quotients/`. Job outputs of this round are in `nf_mw.out` (all fibration logs, cleaned of host lines). The raw per-run logs are private, under `tracks/quotients/job_nf{A,B,C}/`.
