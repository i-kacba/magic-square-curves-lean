# Referee report: the eight-line transcendental ranks and ρ = 426

Subject: `nine/picard/REPORT.md` with `certificate.py`, `count.c`, `frobenius.py`, `elliptic.py`, `quotients.py`,
`certificates.json`, `elliptic_traces.json`, `traces.json`, and the numerical experiment in `nine/picard/numerics/`.
Cross-check: the independent write-up `surfaces/picard/NINE.md`.
Configuration names follow `surfaces/invariants/NAMES.md`.

## Verdict

**Confirmed.** The proof that (T(8a), T(8b), T(8c)) = (9, 10, 8) is correct and complete. The six
Weierstrass models, their singular fibres and trivial lattices are right. They keep the same fibre
configuration at every prime used. Every Frobenius polynomial in the certificate table reproduces
from point counts made with independent code. So do the two pairs of discriminant square classes:
30 and 59 for `8a` E₋, and 6 and 2 for `8c` E₊.

The step for the χ(O) = 3 surface is unconditional. Under the assumption that is refuted, the
reduction has as many divisor classes as Frobenius roots of the form p·ζ. The Tate conjecture for
the reduction is then a consequence, not an input. All three extra algebraic classes on `8c` are
explicit (§(d)), and the third one is not named in the subject.

The remaining caveats concern exposition only (§Defects). None changes a number.

## Statement safe to cite

**Written proof, independently refereed.** Let Y be the minimal resolution of the nine-square
surface over an algebraically closed field of characteristic 0. Let B_I be a smooth projective
model of w² = ∏_{c∈I} (m + iS + jD) for an eight-cell set I. Then:

- T(B_I) = 9, 10, 8 for I of type `8a`, `8b`, `8c`, so ρ(B_I) = 35, 34, 36;
- ρ(Y) = 766 − 256 − (4·9 + 4·10 + 8) = **426**;
- the eight-square surfaces have ρ = 164 (`8a`), 157 (`8b`), 150 (`8c`), from 254 − (81, 87, 96) − (9, 10, 8).

Dependencies:

1. The character decomposition and b₂ = 766. Refereed in `reviews/picard-conflict/REPORT.md`.
2. The sixteen six-line K3 Picard numbers. Refereed in `reviews/picard-k3/REPORT.md`; they give the
   six-line sum 256.
3. Standard inputs:
   - Lefschetz (1,1);
   - Hodge structures of resolved finite quotients (refereed in dependency 1);
   - Kodaira–Néron fibre classification and Shioda–Tate;
   - specialisation of Néron–Severi groups in smooth proper families;
   - Milne's theorem (Tate ⇒ Artin–Tate) for p odd, and Liu–Lorenzini–Raynaud (|Br| is a square).

The subject's labels "unrefereed" and "conditional on K2" are now superseded: both dependencies are refereed.

## What was checked

### (a) Quotients and additivity of T

- I re-derived the three equations w² = H(s)(1−z²)(A−z²)(C−z²) by exact substitution. For `8b` the
  octic is 1/16 of the model.
- I re-derived the maps to E₊ (x = −Hv, y = −Hw) and E₋ (x₀ = AC/v, y₀ = AC·zw/v²,
  x = Hx₀, y = Hy₀). For `8c` I re-derived the map to E₀ from u = S², v = D², w₀ = SDw.
- Each reflection preserves the octic exactly (with w fixed), so it is an automorphism of B over Q.

The invariant subfields are as stated: C(s, z², w) for σ and C(s, z², zw) for τσ. Since τ = −1 on
T(B), T(B) = T(B)^σ ⊕ T(B)^{τσ}. Each summand is the transcendental structure of the resolved
quotient, by the refereed quotient lemma. For `8c` the characters of (σ_S, σ_D) on the forms
1, S, D are (−,−), (+,−), (−,+), as stated. The (+,+) part has no (2,0)-part and is algebraic. Hence
T(8c) = T(E₀) + 2T(E₊).

Strongest evidence that the identification is right: the plane trace on the 9-dimensional
anti-invariant part of `8a` equals the sum of the E₊ and E₋ traces at every count made, for example
5 = 2 + 3, −103 = 4 − 107 and 437 = −286 + 723 at p = 7. The same holds for `8b` at 7, 11 and 13.
For `8c` the difference between the plane trace and T(E₀) + 2T(E₊) is p^r times a sum of signs. For
example it is 3·7, −7², 3·7³ at p = 7 and 11, −11² at p = 11. This is a purely cyclotomic correction,
as expected from the dimension count 11 versus 2 + 2·5.

### (b) The elliptic surfaces

The script computes c₄, c₆ and Δ from the Weierstrass coefficients, at every finite place and at ∞
with weight χ. Its output:

| Surface | χ | Fibres (all minimal) | Euler sum | Rank of Triv |
|---|---:|---|---:|---:|
| `8a` E₊ | 2 | I₀* (0, 1), I₂ (±2), I₂* (∞) | 24 | 18 |
| `8a` E₋ | 3 | I₀* (0), I₂ (±2), I₄ (−1), I₄* (1), I₆* (∞) | 36 | 29 |
| `8b` E₊ | 2 | I₂ (0, −1, ±3), I₂* (1, ∞) | 24 | 18 |
| `8b` E₋ | 3 | I₂ (0, −1, ±3), I₄ (±2), I₂* (1), I₆* (∞) | 36 | 28 |
| `8c` E₊ | 2 | I₀* (0, ±1), I₂ (±2, ∞) | 24 | 17 |
| `8c` E₀ | 2 | III* (0), I₄* (1), I₂ (4), I₃ (∞) | 24 | 20 |

This agrees with the subject's table. The coefficient degrees confirm χ.

There are no I₁ fibres, so all bad places are rational. Mod 7, 11 and 13 (and mod 19 for `8b` E₊)
every model has the identical configuration. This gives smooth models over Z_(p) directly; see
Defect 1. Mod 5 the same holds except for `8b` E₋, where I₂ at −3 and I₄ at 2 merge. The subject
does not use p = 5.

**Lower bounds for ρ** (upper bounds for T) are explicit in every case:

- zero section, general fibre and fibre components;
- for `8c`, the split-curve classes of §(d).

**Upper bounds for ρ.** In every case ρ ≤ b₂ − (non-cyclotomic degree). This is unconditional:
specialised divisor classes have Frobenius eigenvalues p times a root of unity. It already gives
equality for `8a` E₊, `8b` E₊ and `8b` E₋. No Tate statement enters these three.

**The χ = 3 sentence** ("the Tate condition … follows from the assumption refuted in the proof") is
correct. Suppose T(`8a` E₋) = 4, that is ρ₀ = 30. The reductions at 7 and 11 then have ρ_p ≥ 30 by
specialisation and ρ_p ≤ 30 by the root count. Over F_{p^k}, with k even and divisible by every
order involved, the rank of NS equals the pole order. That is the Tate conjecture for the reduction,
so Milne's theorem gives finite Br and the Artin–Tate formula (p odd), and |Br| is a square (LLR).

Here α(X) = χ(O) − 1 = 2, so q^α is a square for every k. The torsion enters squared. Hence
|disc NS_p| ≡ ∏(1 − β^k) ≡ F(1)F(−1) mod squares. The reduction of the reciprocal pairs to k = 2
is verified algebraically. The specialised lattice has finite index in NS_p, so the classes at 7
and 11 must agree; they do not (30 versus 59).

The same argument for `8c` E₊ uses only K3 facts: 6 versus 2. No step needs more than this.

### (c) Point counts

`check_traces.py` counts with field arithmetic from Sage's GF(q) (Conway polynomials), not the
subject's tables. It evaluates each cubic literally from a₂, a₄, a₆ and handles ∞ by its own chart.
The sum Σ_{s∈P¹} Σ_x χ(f_s(x)) is the trace on H²/Triv. This is the standard argument, which I
checked: a Frobenius-stable tree of n rational curves has 1 + q·(fixed components) points, so
nonsplit fibres need no extra bookkeeping. Results:

| Model | p | Traces (r = 1, 2, 3) | Unique reciprocal polynomial, normalised | Non-cyclotomic degree | F(1)F(−1) class |
|---|---:|---|---|---:|---:|
| `8a` E₊ | 11 | 12, −252, −1044 | t⁴ − 12/11 t³ + 18/11 t² − 12/11 t + 1 | 4 | — |
| `8a` E₋ | 7 | 3, −107, 723 | (t−1)(t² − 2/7 t + 1)(t² + 6/7 t + 1) | 4 | 30 |
| `8a` E₋ | 11 | −9, −3, 1791 | (t−1)(t⁴ + 20/11 t³ + 262/121 t² + 20/11 t + 1) | 4 | 59 |
| `8b` E₊ | 19 | 12, 68 | t⁴ − 12/19 t³ + 2/19 t² − 12/19 t + 1 | 4 | — |
| `8b` E₋ | 11 | 2, −266, −2254 | degree 6, irreducible, non-integral | 6 | — |
| `8c` E₊ | 7 | −11, 149, −1499 | (t+1)³(t² − 10/7 t + 1) | 2 | 6 |
| `8c` E₊ | 11 | −3, 317, 3669 | (t+1)(t−1)²(t² + 14/11 t + 1) | 2 | 2 |

This is identical to `certificates.json`. All 45 entries of `elliptic_traces.json` (p = 7, 11, 13;
r ≤ 3) also reproduce, as do the stored plane sums in `traces.json` for q = 5, 25, 125, 7, 49, 343,
11, 121, 13, 169. I did not recount the plane sums for r ≥ 4. They enter only the auxiliary remarks
on p = 5 and 7.

**Quadratic characters.** On B_I itself all singular points of the branch octic are rational double
or triple points of the retained lines. Their exceptional curves are irreducible over F_p: a conic
with a rational point, and a D₄ tree whose components are each defined over F_p. So the obvious
lattice has trivial Frobenius action and the plane character sum is exactly the trace on its
complement.

Quadratic characters arise only at triple points disjoint from I on the full cover, which is
erratum E3 of the K3 review, and on the elliptic models through nonsplit fibres. The point-count
identity absorbs the nonsplit fibres. Reconstruction from the traces in the table gives a unique
polynomial in each row, as claimed.

### (d) The three extra classes on `8c`

The anti-invariant part has dimension 11 and T = 8, so there are exactly three extra classes. All
three are explicit. The sheets of each split curve are smooth rational curves with K·C = deg C. Each
difference δ = C⁺ − C⁻ therefore has δ² ≤ −6 or −8, so δ ≠ 0, and δ is orthogonal to the 33
obvious classes.

| Curve | Restriction of the octic | Field of the sheets | Galois character | (σ_S, σ_D)-character |
|---|---|---|---|---|
| line m = 0 | (SD(S² − D²))² | Q | 1 | (−,−), inside the E₀ piece |
| circle m² = S² + D² | −4(S²D²)² | Q(i) | χ₋₄ | (+,+) |
| conic m² = S² − 3D² | (4/27)((S² − m²)(S² − 4m²))² | Q(√3) | χ₁₂ | (+,+) |

**The χ₁₂ class comes from the conic m² = S² − 3D²**, or equally from its mirror m² = D² − 3S².
In the quotient plane (u, v) = (S², D²) this conic is the line through two nodes of the branch
quartic (1 − u)(1 − v)(v² − 2(1+u)v + (1−u)²), at (1, 0) and (4, 1). In the original plane it passes
through the triple points (1 : ±1 : 0) and the double points (1 : ±2 : ±1).

The three Galois characters 1, χ₋₄, χ₁₂ are distinct, so the classes are independent. This
identifies the three projections 0.88, 0.86, 0.93 in `numerics/oct_chars_2600.out`. It also gives
T(8c) ≤ 8 directly, without the parity step.

The subject's count is consistent with this. It uses two classes for T(8c) ≤ 9 and then parity
(T(8c) = 2 + 2T(E₊)) for T(E₊) ≤ 3. Its third class is implicit in T(E₊) = 3. The (+,+) part is
then 2-dimensional and spanned by the circle and the χ₁₂ conic, in agreement with
dim V_χ₀₀ = 2 in `surfaces/picard/NINE.md`. The Frobenius polynomials of that piece in
`surfaces/picard/octic_pieces_8c.json` are exactly (x − χ₋₄(p)p)(x − χ₁₂(p)p):

- x² − 25 at p = 5;
- (x + 7)² at p = 7;
- x² − 121 at p = 11;
- (x − 13)² at p = 13.

A third route for the χ = 2 pieces: after v = 1 + sx, the E₊ double planes of `8a` and `8c` are
projectively equivalent, over Q, to the six-line types 6g and 6l (independent frame search in
`check_geometry.py`). The refereed ranks ρ = 18 and 19 then give T = 4 and T = 3 with no new
arithmetic.

### (e) By-products

My own D₄ orbits on the 84 six-subsets reproduce the 16 types, with names attached through the
representatives in `configurations.json`. The six-subsets of each eight-set:

- `8a`: 6a², 6b⁴, 6c³, 6d, 6e², 6f⁴, 6g², 6h², 6j², 6k, 6m, 6n², 6o²; sum 81;
- `8b`: 6a, 6b², 6d², 6e², 6f², 6g⁴, 6h⁴, 6i³, 6l², 6m², 6n², 6o, 6p; sum 87;
- `8c`: 6e⁸, 6j⁴, 6k², 6l⁴, 6n⁸, 6p²; sum 96.

Each list has 28 entries, and the sums use the refereed ranks. ρ = 254 − (81, 87, 96) − (9, 10, 8)
= 164, 157, 150. All three lie in the refereed intervals 164–167, 157–161 and 147–152. The double
planes have ρ = 44 − T = 35, 34, 36.

### (f) Final arithmetic

The nine-square sum is 256, and the released cells give 4 `8a`, 4 `8b` and 1 `8c`. So
ρ(Y) = 766 − 256 − 84 = 426. The subject's `certificate.py` and `quotients.py` run and reproduce their output.

## Defects

None affects a number or the validity of the proof.

1. **The good-reduction paragraph of §3 is asserted, not shown.** It says "The fixed locus is smooth
   over the base", and the specialisation step rests on it.
   - *Repair:* the Weierstrass models already have identical Kodaira configurations mod 7, 11, 13
     and 19 (checked here). The rational double points then lie along sections of constant type, so
     their simultaneous resolution is a smooth projective model over Z_(p) with the right generic
     and special fibres.
   - *Action:* replace the paragraph by this check, or cite it.
2. **Status labels are outdated.** "Written proof, unrefereed" and "conditional on K2" should become
   "written proof, independently refereed", with the dependencies listed above.

## Uncertain concerns

- The auxiliary remarks of §3 are not recomputed here: the non-cyclotomic degrees 6, 8, 4 at p = 5
  and 6, 6, 6 at p = 7, and the extra degree-10 candidate at p = 7. They need plane sums up to
  r = 5 or 6. They are not used in the proof.

## Optional suggestions

- Name the χ₁₂ conic m² = S² − 3D² in §2. All three extra classes on `8c` are then explicit, and the
  bound T(8c) ≤ 8 no longer needs parity.
- Mention the 6g and 6l identification as an alternative to the Artin–Tate step for the K3 pieces.
  It is already printed by `quotients.py`.
- State the trace identity (plane trace of `8a` and `8b` equals E₊ + E₋) as a consistency check.

## Cross-check with `surfaces/picard/NINE.md`

Every piece has at least two complete, independent arguments. Together they leave no gap.

| Piece | This subject | `NINE.md` | Third check |
|---|---|---|---|
| `8a` σ+ (E₊, K3) | Triv + no Tate root at 11 | no Tate root at 11 (same polynomial) | ≅ 6g, refereed ρ = 18 |
| `8a` σ− (E₋, p_g = 2) | Artin–Tate classes 30 ≠ 59 (complete; Tate automatic) | MW rank 0 via Gusić–Tadić and ellrank (complete) | — |
| `8b` σ+ (E₊, K3) | Triv + no Tate root at 19 | no Tate root at 5 | p = 5 polynomial reproduced here from E₊: t⁴ + 6/5 t² + 1 |
| `8b` σ− (E₋, p_g = 2) | Triv + no Tate root at 11 (unconditional) | no Tate root at 11 (same polynomial) | — |
| `8c` χ_SD (E₀) | Triv rank 20 | δ_{m=0} and h^{2,0} | — |
| `8c` χ_S, χ_D (E₊) | Artin–Tate 6 ≠ 2 | van Luijk on K3_S | ≅ 6l, refereed ρ = 19 |
| `8c` χ₀₀ | Lefschetz (1,1) | Lefschetz (1,1) | explicit circle and χ₁₂ conic |

On the doubtful steps named for `NINE.md`:

- **"No Tate root at one prime"** is applied to the isotypic pieces V_χ of the board involutions.
  These are Galois-stable, since the involutions are defined over Q, and Frobenius-stable on the
  good model. So the inference that the piece is entirely transcendental is valid. The pieces'
  polynomials agree exactly with the elliptic ones computed here:
  - `8a` σ+ at 11;
  - `8b` σ− at 11;
  - `8b` σ+ at 5;
  - the `8a` σ− traces at 5, 7, 11, 13;
  - the `8c` χ_S non-cyclotomic factors at 5, 7, 11.
- **The Mordell–Weil argument (N6, N7) is complete.**
  - The statement of Gusić–Tadić, Theorem 1.1, was checked against arXiv:1409.7189v2. Condition (A)
    asks, for every nonconstant square-free divisor h in Z[t] of any one of the three products
    (e_i − e_j)(e_i − e_k), that h(t₀) is not a square in Q.
  - `octic_8a_mw.gp` tests all three products and all sign and content factors. It reproduces rank
    bounds [0, 0] at t₀ = 21, −22, −30.
  - Lemma N6 needs the (−6/·)-isotypic part of Triv ⊗ Q to vanish, and it does. The additive fibres
    I₀*, I₄* and I₆* carry the full rational 2-torsion, which injects into their component groups in
    characteristic 0, so all their components are Galois-fixed. The I₄ fibre gives (−2/·): its node
    in the subject's model is x²(x − 8) at s = −1. The four primes 5, 7, 11, 13 separate the eight
    characters unramified outside 6.
- **A wrong value in N4, harmless to its conclusion.** The Artin–Tate class of K3_S at p = 11 is
  stated as −1. `octic_pieces.sage` takes n = lcm of the orders of the Tate roots of the χ_S piece
  only, which gives n = 1 at p = 11. But n must make every class of the whole K3_S rational with
  eigenvalue qⁿ.
  - With n = 1 that is impossible. Artin–Tate over F₁₁ and F₁₂₁ would give
    |Br(F₁₂₁)|/|Br(F₁₁)| = 11(2 − 14/11) = 8, not a square.
  - The correct class is −2, from F(1)F(−1) = 288/121. It still differs from −6 at p = 5, so the
    van Luijk step stands.
  - At 13, n = 1 and n = 2 agree, giving −3. At 5 and 7 the piece itself forces even n.
- **A minor wording error in N4.** The kernel {1, σ_D, σ_Sι, σ_Sσ_Dι} fixes the characters
  (σ_S, σ_D, ι) = (+,+,+) and (−,+,−). So H²(K3_S) contains the invariant part and V_χ_S, not V_χ₀₀.
  The conclusion is unchanged.

## Reproduction

From the repository root. Sage's Python is the `sage -python` of the project tools.

| Command | Check | Time |
|---|---|---|
| `.venv/bin/python -B -I reviews/nine-picard/check_geometry.py` | quotient identities; fibre types over Q and mod 5, 7, 11, 13, 19; 6g/6l frames; split curves on `8c` with characters; six-line accounting | 45 s |
| `sage -python reviews/nine-picard/check_traces.py OUT.json` | point counts of the six models at 7, 11, 13 (r ≤ 3) and 19 (r ≤ 2); reciprocal reconstruction; F(1)F(−1) classes; plane sums at 5, 7 (r ≤ 3) and 11, 13 (r ≤ 2) | 15 s CPU |
| `sage -python reviews/nine-picard/check_traces.py OUT.json 5:3` | the same counts at p = 5, for the cross-check (the `8b` E₋ row at 5 is bad reduction) | 2 s |

Results are in `traces_referee.json`. All arithmetic is exact.

## Statements for Lean

- The polynomial identities of the quotient maps (this report §(a)).
- The restrictions of the `8c` octic to the line, the circle and the χ₁₂ conic.
- The Newton reconstructions and F(1)F(−1) square classes from the integer traces in the table.
- The six-subset type counts and the final arithmetic.

Fibre classification, specialisation and Artin–Tate remain named geometric inputs.

## Next

1. Integrate ρ(Y) = 426 with the status above. Update the labels and the §3 good-reduction
   paragraph of `nine/picard/REPORT.md`, and the class at p = 11 in `surfaces/picard/NINE.md`.
2. For an explicit lattice: the two classes missing from the corrected 424-rank matrix can be
   sought among pullbacks of the `8c` and `8a`/`8b` split-curve differences. On the nine-square
   surface they live in the eight-line characters.
