# The Picard number of the nine-square surface

Track `picard`, written 2026-12-03 in answer to the question "what is ρ of the nine-square surface
exactly?". Status labels as in the project rules. Configuration names are those of
`surfaces/invariants/configurations.json`.

## Outcome

**Theorem N.** The transcendental ranks of the three eight-line double planes w² = Π_{c∈A} l_c are:

| type | released cell | dim H²(Õct)^− | T(Oct_A) |
|---|---|---|---|
| 8a | an edge midpoint | 9 | **9** |
| 8b | a corner | 10 | **10** |
| 8c | the centre | 11 | **8** |

Consequently, for the minimal resolutions:
- **ρ(X̃_9) = 766 − 256 − (4·9 + 4·10 + 8) = 426** for the nine-square surface;
- **ρ(X̃_8a) = 254 − 81 − 9 = 164**, **ρ(X̃_8b) = 254 − 87 − 10 = 157**, **ρ(X̃_8c) = 254 − 96 − 8 = 150**
  for the eight-square surfaces.

The value 256 is the six-line transcendental sum Σ_{84 six-subsets} (22 − ρ(K3_T)) from `REPORT.md`,
Theorem K2, which has been refereed (`reviews/picard-k3/`). The formula is Theorem E3 of `REPORT.md`:

  ρ(X̃_9) = 766 − Σ_{|T|=6} (22 − ρ(K3_T)) − Σ_{|T|=8} T(Oct_T).

Here 4 eight-subsets are of type 8a, 4 of type 8b and 1 of type 8c. In particular:
- Auel–Singer's lower bound 518 (arXiv:2609.09351v1, Theorem 3) is false, and so is their
  expectation ρ = 544 (Remark 5.2).
- The value 426 is above the rank 424 of the corrected Auel–Singer matrix reported by the referee in
  `reviews/picard-conflict/`. So 2 classes remain to be exhibited on the nine-square surface itself.

*Status: computer algebra (exact) + written proof, unrefereed.* The inputs:
- the eigenspace formula (Theorem E3, refereed);
- the twisted trace formula (Lemma N1);
- Tate's conjecture and the Artin–Tate formula for K3 surfaces over finite fields, used for one
  piece of 8c;
- Gusić–Tadić's injectivity criterion (J. Number Theory 148 (2015) 137–152, Theorem 1.1), used for
  one piece of 8a.

## N1. Splitting the eight-line pieces by symmetry

Oct_A: w² = f_A = Π_{c∈A} l_c, |A| = 8. The branch octic has only double and triple points (A₁ and D₄
singularities). So for the minimal resolution:
- p_g = h⁰(O(1)) = 3, q = 0, b₂ = 44;
- the invariant part under ι: w ↦ −w has rank 29 + t₃, all algebraic and defined over Q;
- V := H²(Õct)^− has dimension 15 − t₃ = 9, 10, 11, with h^{2,0}(V) = 3;
- T(Oct_A) = dim V − rank(NS ∩ V).

The stabiliser of A in the board group acts on Oct_A by (x, w) ↦ (g x, w):
- 8a: the involution σ: D ↦ −D;
- 8b: σ: S ↔ D;
- 8c: the whole board group, of which we use the Klein group {1, σ_S, σ_D, σ_Sσ_D} of sign changes.

H^{2,0}(V) is spanned by g(s, d) ds∧dd/w with g ∈ ⟨1, s, d⟩ (chart m = 1). The characters on it:
- 8a: σ acts by −1 on g = 1, s and by +1 on g = d;
- 8b: σ acts by −1 on 1, s + d and by +1 on s − d;
- 8c: g = 1 ↦ (σ_S, σ_D) = (−,−), g = s ↦ (+,−), g = d ↦ (−,+).

The transcendental part is the smallest Hodge substructure containing H^{2,0}. So it is the sum of its
isotypic pieces, and a piece without (2,0)-part contributes nothing:

  T(Oct_A) = Σ_χ T(V_χ),   2·h^{2,0}(V_χ) ≤ T(V_χ) ≤ dim V_χ − rank(explicit algebraic classes in V_χ).

**Lemma N1 (twisted traces).** Let p ≥ 5, q = p^k, and g one of the involutions above, lifted by
w ↦ w. Then

  tr(Frob_q ∘ g | V) = Σ_{(a:b:c)∈P²(F_q)} χ_q(f_A(M·diag(r₁, r₂, r₃)·(a, b, c))),

where M is an eigenbasis of g, r_i = 1 on the +1-eigenvectors, r_i = √n (n a non-square of F_q) on the
−1-eigenvectors, and f_A(…) ∈ F_q because f_A is g-invariant.

*Proof.*
1. A point P with Frob(P) = g(P) projectively has a representative with Frob(P) = g(P) exactly, so its
   +1-coordinates lie in F_q and its −1-coordinates in √n·F_q. This representative is unique up to
   F_q^×, so each point is counted once.
2. The two points over P are fixed by Frob∘g̃ iff w^q = w, i.e. iff χ_q(f_A(P)) = 1.
3. The rest is the argument of Lemma K1 of `REPORT.md`: the exceptional classes are ι-invariant, so
   they contribute nothing to the anti-invariant trace. ∎

*(written proof, unrefereed)*

The isotypic traces are tr(Frob_q | V_χ) = |Γ|⁻¹ Σ_g χ(g) tr(Frob_q ∘ g | V).

Computation (`octic_twisted.py`, numpy over F_q; `octic_twisted.json`):
- coverage: p = 5 (k ≤ 4), 7, 11, 13 (k ≤ 3), and every p from 17 to 43 (k ≤ 2);
- checks:
  - the untwisted traces agree with the independent counter `octic_frobenius.py` (q = 5, 25, 125, 7, 49);
  - all isotypic traces are integers;
  - for 8a the σ-odd traces agree with an independent elliptic model at 12 primes (see N3).

`octic_charpoly.sage` and `octic_pieces.sage` rebuild each piece's characteristic polynomial from
Newton's identities and the functional equation. The dimension of each piece is the only degree
consistent at every prime and summing to dim V:
- 8a: (σ = +1, σ = −1) = (4, 5);
- 8b: (4, 6);
- 8c: (χ₀₀, χ_S, χ_D, χ_SD) = (2, 3, 3, 3), where χ_S is the character with σ_S ↦ −1, σ_D ↦ +1.

By Tate's theorem on the cycle class map, the number of roots p·ζ (ζ a root of unity) bounds
rank(NS ∩ V_χ) over F̄_p, hence over Q̄. So T(V_χ) ≥ dim V_χ − #Tate roots at any good prime.

## N2. 8b: T = 10

| piece | h^{2,0} | dim | prime with no Tate root | polynomial there |
|---|---|---|---|---|
| σ = +1 | 1 | 4 | p = 5 | x⁴ + 30x² + 625 |
| σ = −1 | 2 | 6 | p = 11 | x⁶ − 2x⁵ + 135x⁴ + 484x³ + 16335x² − 29282x + 1771561 |

Both pieces are entirely transcendental, so T(8b) = 10. *(computer algebra + Lemma N1)*

## N3. 8a: T = 9

**σ = +1 piece** (h^{2,0} = 1, dim 4). At p = 11 its polynomial is x⁴ − 12x³ + 198x² − 1452x + 14641,
with no Tate roots (likewise at p = 13, 37). So T = 4.

**σ = −1 piece** (h^{2,0} = 2, dim 5).
- An odd-dimensional piece always has a real root ±p, and here there is exactly one Tate root at
  every determined prime: 5, 7, 11, 13, 37. So T ∈ {4, 5}.
- The sign of that root is (−6/p) at every such prime. This is the determinant character, so it is
  consistent with either value.

We decide between 4 and 5 with an elliptic fibration.

**Proposition N5.** The σι-quotient of Oct_8a (σ: D ↦ −D) is birational to the elliptic surface over
P¹_λ

  E: λ(λ+1)·V² = (W − (λ²−1)²)(W − λ²(λ+1)²)(W − λ²(λ−1)²).

Its invariants and fibres:
- χ = 3, p_g = 2, b₂ = 34;
- singular fibres I₆* (λ = 0), I₄* (λ = −1), I₄ (λ = 1), I₂ (λ = ±1/2), I₀* (λ = ∞), with Euler
  numbers 12 + 10 + 4 + 2 + 2 + 6 = 36;
- trivial lattice of rank 2 + 10 + 8 + 3 + 1 + 1 + 4 = 29;
- T(V_{σ=−1}) = 34 − 29 − rank E(Q̄(λ)) = 5 − rank E(Q̄(λ)).

*Derivation.*
1. f_8a = [(m−S)² − D²]·m·[m² − D²]·[(m+S)² − D²]·(m+S) is even in D.
2. The σι-invariant function y = D·w satisfies y² = z·F(m, S, z) with z = D². In the chart m = 1:
   y² = (1+s)·z·((1−s)² − z)(1 − z)((1+s)² − z).
3. The pencil s = const is a genus-one fibration with the section z = 0. With λ = 1/s and z = 1/X it
   becomes the displayed model, up to a quadratic twist by squares.
4. Shioda–Tate gives ρ = 29 + rank.

*(written proof, unrefereed)*

*Independent check* (`octic_8a_check.gp`). The trace on the essential lattice, −Σ_{λ∈P¹(F_p)} a_λ(E),
with the bad fibres contributing (−2/p), (6/p), (−2/p), 0, equals the twisted trace of the σ-odd piece
at every prime from 5 to 43. The values are 1, 3, −9, 7, 3, 5, 25, −7, 11, −17, 11, −19.
*(computer algebra)*

**Lemma N6.** Suppose rank E(Q̄(λ)) > 0. Then the twist E^(−6), with −6λ(λ+1) in place of λ(λ+1), has
positive rank over Q(λ).

*Proof.*
1. The algebraic part of V_{σ=−1} is then a Galois-stable line, with a quadratic character ε.
2. The character ε is unramified outside 2 and 3, because the octic has good reduction at p ≥ 5.
   On the line, Frob_p acts by ε(p)·p, so it is the unique Tate root. Among the characters of
   c = ±1, ±2, ±3, ±6, only c = −6 matches the signs at p = 5, 7, 11, 13.
3. In NS of the elliptic surface the anti-invariant part is spanned by two Galois-stable lines:
   - C₁ − C₃, from the I₄ fibre. Its tangents 2V² = W²(W − 4) are split by √−2, so its character
     is (−2/·).
   - MW ⊗ Q.
   Since (−6/·) ≠ (−2/·), the line of character (−6/·) is a section class.
4. A section with character (−6/·) gives, after multiplying by the order of the torsion, a point of
   E^(−6)(Q(λ)) of infinite order. ∎

*(written proof, unrefereed)*

**Proposition N7.** rank E^(−6)(Q(λ)) = 0.

*Proof.*
- Specialise at λ₀ = 21, also at λ₀ = −22 and λ₀ = −30, using `octic_8a_mw.gp`.
- Injectivity. Gusić–Tadić's condition (A) holds at these λ₀: for every non-constant square-free
  divisor h in Z[λ] of the three products of differences of the roots, h(λ₀) is not a rational square.
  The script checks all such h. So E^(−6)(Q(λ)) → E^(−6)_{λ₀}(Q) is injective.
- Rank 0 at λ₀. PARI's ellrank gives the rank bounds [0, 0] for E^(−6)_{λ₀}(Q) (a 2-descent upper
  bound). ∎

*(computer algebra + published criterion)*

Hence rank E(Q̄(λ)) = 0, so T(V_{σ=−1}) = 5 and **T(8a) = 4 + 5 = 9**.

## N4. 8c: T = 8

Write f_8c = (m² − S²)(m² − D²)((m² − S² − D²)² − 4S²D²) = F(u, v, z), with u = m², v = S², z = D².

| piece | h^{2,0} | dim | T | reason |
|---|---|---|---|---|
| χ₀₀ | 0 | 2 | 0 | no (2,0)-part; spanned by the split classes of the circle m² = S² + D² (character of Q(i)) and of the conic m² = S² − 3D² (character of Q(√3)), as recorded by the referee (`reviews/nine-picard/`) |
| χ_SD | 1 | 3 | **2** | contains the algebraic class δ_{m=0}; T ≥ 2 |
| χ_S | 1 | 3 | **3** | van Luijk on the K3 quotient (below) |
| χ_D | 1 | 3 | **3** | conjugate to χ_S by the board symmetry S ↔ D |

**The class δ_{m=0}.** On m = 0 the eight forms pair up as ±(iS + jD), so f_8c|_{m=0} = (SD(S+D)(S−D))².
The line splits into two curves C±, and δ = C⁺ − C⁻ has δ² = 2C̄² − 2C̄·B = 2(1 − 4) − 0 = −6.
Both σ_S and σ_D reverse the sign of SD(S+D)(S−D), so δ lies in the χ_SD piece.
- Frobenius corroborates this: the real root of the χ_SD polynomial is +p at every prime where it is
  determined and the piece is not supersingular (p = 7, 13, 19, 31, 37), as for a class defined
  over Q.
- The remaining pair has the Artin–Tate class −3 at every such prime (CM by Q(√−3)).

**The χ_S piece.** The kernel of χ_S on ⟨σ_S, σ_D, ι⟩ is {1, σ_D, σ_Sι, σ_Sσ_Dι}. Its quotient is
birational to the K3 double plane

  K3_S: y² = u·v·(u − v)(u − z)·((u − v − z)² − 4vz),

with invariant function y = S·w (degree adjusted by u). Its branch sextic has singularities D₄
(0:0:1), D₆ (1:0:1), A₃ (0:1:1), and A₁ at (0:1:0), (1:1:1), (1:1:0), (1:1:4), (1:4:1).
- These keep their types mod every p ≥ 5, and the conic is smooth for odd p (determinant −4). So the
  minimal resolution has good reduction at p ≥ 5.
- H²(K̃3_S) ⊗ Q_ℓ contains V_{χ_S}, with algebraic complement. The complement contains the part of
  H²(Õct)^+ invariant under σ_S and σ_D, but not V_{χ₀₀}: σ_Sι acts by −1 there. So the non-Tate
  Frobenius roots of K̃3_S are those of V_{χ_S}. At p = 5 the polynomial is (x + 5)(x² − 2x + 25), and
  at p = 11 it is (x − 11)(x² + 14x + 121).
- Hence ρ(K̃3_S ⊗ F̄_p) = 20 at both primes. The algebraic classes of K̃3_S have quadratic Galois
  characters, so all its Tate classes are defined over F_{p²}. Lemma K4 with n = 2 gives the Artin–Tate
  classes −6 (p = 5) and −2 (p = 11).
  - Further classes, also with n = 2: −6 at 7, −3 at 13, −10 at 19.
  - Correction (referee, `reviews/nine-picard/`): an earlier version gave −1 at p = 11. That value used
    n = 1, which is wrong because the complement has the eigenvalue −11. The conclusion is unchanged.
- Two different classes exclude ρ(K̃3_S ⊗ Q̄) = 20 (van Luijk). So T(K3_S) = T(V_{χ_S}) = 3.
- *Independent check* (`octic_8c_check.gp`). The plane character sum Σ_{P∈P²(F_p)} χ(f_S(P)) of K3_S
  equals the twisted trace of the χ_S piece at every prime from 5 to 43. The values are −3, 3, −3, −9,
  17, −17, 9, 21, 27, −1, 9, 39. The A₃ point contributes nothing once its exceptional chain is
  counted correctly. This confirms that K3_S carries the χ_S piece. *(computer algebra)*

So **T(8c) = 0 + 2 + 3 + 3 = 8**. *(computer algebra + written proof, unrefereed)*

## N9. Explicit curves spanning NS(X̃_9) ⊗ Q (round 2, unrefereed)

**Proposition N9.** NS(X̃_9) ⊗ Q is spanned by the classes of explicit curves. The spanning system:
- the 256 node curves;
- all components over the 60 non-branch lines through two of the 20 crossing points;
- the ramification curves over the nine cell lines;
- the split conics of every six-cell type, transported by the board symmetries to all 84 six-subsets;
- for the 8c character, the circle m² = S² + D² and the conics m² = S² − 3D², m² = D² − 3S².

Their classes have rank **426 = ρ(X̃_9)**. Every one of the 256 characters reaches its algebraic dimension:

| size of T | 0 | 2 | 4 | 6 | 8 | total |
|---|---|---|---|---|---|---|
| rank of the explicit classes | 9 | 120 | 198 | 96 | 3 | **426** |
| algebraic dimension (Theorem E3, K2, N) | 9 | 120 | 198 | 96 | 3 | 426 |

Each character's Gram matrix is negative semidefinite, as the Hodge index theorem requires.

For the 8c character (T = all cells but the centre) the classes on the octic double plane are:

| curve | δ² | sheets over | pairing with the others |
|---|---|---|---|
| m = 0 (ramification curve of the centre cell) | −6 | Q | 0 |
| circle m² = S² + D² | −8 | Q(i) | 0 |
| conic m² = S² − 3D² | −8 | Q(√3) | 0 (and +8 with the conic m² = D² − 3S², whose class is its negative) |

These span the three algebraic dimensions of the 8c piece (N4). On X̃_9 each class is the alternating
sum of the components over that curve (Lemma L1, with the factor 1/2 for a ramification curve). The 8a
and 8b characters have no algebraic classes (N2, N3).

*Method* (`nine_lattice.sage`; output `nine_lattice.json` with the per-character data and the Gram
matrices of the eight-line characters):
- For every even T, the script computes the Gram matrix of the node differences E_p⁺ − E_p⁻ and of the
  split classes δ^T_C on the double cover W_T, with the rules of Lemma K3 / L1.
- It adds the rules of Lemma S2 (`REPORT.md`) for curves tangent to a line of T at a triple point:
  - the extra centre E_p ∩ L̃_a counts in C̄²;
  - two curves with a common tangent there separate on the second exceptional curve when their
    curvatures differ.
- The circle and the √3-conics meet only at such points: at (1 : ±1 : 0), with curvatures 1/2 and
  −3/2 along m ∓ S.
- Pairs not decided by the rules are dropped. None were needed.

*Status: computer algebra (exact) + Lemmas L1, K3, S2, unrefereed. Provisional: a run on 7g that
also uses Lemma S2 gave non-integral entries whose cause is not yet found (`REPORT.md`, section S).*

**Relation to the corrected Auel–Singer system (rank 424).** The two classes missing from it are not
identified here. That needs the character decomposition of their 1204 curves (`reviews/picard-conflict/`
has the equations). The likely candidates are the two 8c classes from the circle and the √3-conic (the
χ₀₀ sub-piece of N4). This is a guess suggested by the nine-picard referee, not a statement. The present system answers the question independently:
the Picard group of X̃_9 is generated rationally by known curves. Whether it is generated integrally is
the saturation question of `REPORT.md`, section S.

## Statements for Lean

- **Polynomial identities.** The identity f_8c(0, S, D) = (SD(S+D)(S−D))². The factorisation of f_8c
  in u, v, z. The Weierstrass model of N5 (the substitution identities).
- **Gusić–Tadić condition (A) at λ₀ = 21.** Finitely many evaluations, each "not a square",
  certified by a prime p with (h(λ₀)/p) = −1.
- **Euler numbers and lattice ranks of N5.** 12 + 10 + 4 + 2 + 2 + 6 = 36 and
  2 + 10 + 8 + 3 + 1 + 1 + 4 = 29.
- **The arithmetic of Theorem N.** 766 − 256 − 84 = 426, from the per-type values as named
  hypotheses.

## Reproduction

All scripts are in this folder (times on a loaded machine).

| command | output | time |
|---|---|---|
| `python octic_twisted.py NAME P K` for NAME ∈ {8a, 8b, 8c} and the primes above | `octic_twisted.json` | ~20 min in total |
| `python octic_frobenius.py 5 3; python octic_frobenius.py 7 2` | `octic_traces.json` (check) | 1 min |
| `sage octic_charpoly.sage` | piece dimensions, `octic_charpolys.json` | 10 s |
| `sage octic_pieces.sage 8a p=4 m=5` (and `8b p=4 m=6`, `8c 00=2 S=3 D=3 SD=3`) | `octic_pieces_*.json` | 10 s |
| `gp -q octic_8a_check.gp` | essential traces of the elliptic model | 1 s |
| `gp -q octic_8a_mw.gp` | condition (A) and ranks at λ₀ | 1 s |
| `gp -q octic_8c_check.gp` | plane sums of the K3 model of χ_S | 1 s |
| `NO_CENSUS=1 sage nine_lattice.sage 9a` | per-character ranks on X̃_9, `nine_lattice.json` (N9) | 30 s |
| `sage octic_split.sage` | split lines and conics through crossing points: none for 8a and 8b; for 8c the line m = 0 (piece χ_SD) and one conic (piece χ₀₀), `octic_split.json` | 3 min |
