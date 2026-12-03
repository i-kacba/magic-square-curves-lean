# Stage V, part 2: the framework on the uncovered cases of the squares; fibrations; squares vs cubes

Continuation of [`FRAMEWORK.md`](FRAMEWORK.md) and [`CUBES.md`](CUBES.md). Status labels as in the
repository README. Scripts are in `general/scripts/` and data in `general/data/`. Written while the
attack was being wound down. The cube computations planned for this round (rational cubics and quartics
in the base) were dropped; see "State for resumption".

## Outcome

1. **Correction (from the referee of `FRAMEWORK.md`).** Proposition 3.2(b) is false for composite
   exponents.
   - The referee's counterexample: `d = 4`, the coordinate arrangement, `C = (1 : −t² : 1 + t)`.
   - §3–§5 of `FRAMEWORK.md` are now stated for **prime `d`**, the only cases used (`d = 2, 3`).
   - Remark 3.2′ gives the corrected class for composite `d`. A relation of order `e` carries its class
     in `k*/k*^e`, read off from `a = (d/e)·b`.
   - All `d = 3` statements were rechecked; none changes.
2. **Isolation (Theorem I).** On a seven-, eight- or nine-square surface, a positive-dimensional family
   of plane curves has lifts of genus ≥ 2 except for finitely many members. So the family statement
   (Proposition 3.4) never applies to genus ≤ 1 curves on `X_A` itself. It applies to families on the
   six-cell K3 surfaces, and to linear systems of higher-genus curves.
3. **Reduction of the uncovered cases (a) and (b) to K3 families (Proposition K3).** A plane curve whose
   lift to a seven-square surface has geometric genus 1 is a special member of a positive-dimensional
   family of plane curves whose lifts to a six-cell K3 surface `X_{A∖c}` have genus 1. In the
   rational-base case (a) there are at least three such cells `c`, and in case (b) every cell works.
   Its obstruction class is the value of that family's class function at the special member,
   corrected by the seventh cell.
4. **Theorem T4 (four tangents), the replacement for Lemma F at tangency places.**
   - For four cell lines `Q`, no three concurrent, **every** smooth conic over `Q` tangent to all four
     has the four-cell relation in its relation group. Its class is a constant of the family,
     `λ_Q = det(a,b,c)·det(a,b,e)·det(a,c,e)·det(b,c,e)`, independent of the conic and of its other
     contacts.
   - `λ_Q` is exactly the Galois character `c_T` of the del Pezzo piece `NS_T` (`T = Q`) of Theorem F.
     The distributions over the 78 four-sets coincide: 50 trivial, 12 of class 3, 8 of class 6, 4 of
     class −2, 4 of class −3.
   - Checked against every census conic over `Q` with at least four tangent cells: 15 conics, 41
     (conic, four-set) pairs, all agree, evaluated at rational points, independently of Lemma T.
   - For the 50 four-sets with `λ_Q = 1`, the members of the family on which all tangent-pair classes
     are trivial form a genus-0 curve with a rational point. So those families are obstructed only by
     their other cells.
5. **Case (b): genus-one curves with `B = 0` (Proposition D).** The obstruction splits into the constant
   class `κ` and a 2-descent condition. When `κ = 1`, the boards on the curve form a coset of a subgroup
   of finite index in `E(Q)`.
6. **Case (c): `Y² ≥ 0` (Proposition L).** Either `h⁰(O(Y)) = 1`, and Theorem F′ of `exotic/second/`
   applies, or `Y` is a special member of the linear system `|Y|`, to whose members Proposition 3.4
   applies.
7. **Pulled-back fibrations (Proposition P).** For the pencil of lines through any triple point `p` of
   any seven-cell configuration, the lines with trivial obstruction class form the curve
   `x² + z² = 2y²` in the slopes of the three cells at `p`. It is ≅ `P¹` over `Q`.
   - The five K3 fibrations of `7b` are such pencils. For them this trivial-class locus is the base conic
     together with the square root of `g₁`, and the normal form's parameter `a` already parametrises it.
   - Over it, the fibres lift with genus 5.
   - So **in these fibrations the obstruction class imposes no finiteness at all**. What stands between
     them and infinitely many boards is genus, not a class.
8. **Cubes: the rank of `x³ + y³ = z³` over `Q(∛2)` is 0**, with torsion of order 6. So the two
   non-degenerate conics K1, K2 of `CUBES.md` carry only finitely many points over `Q(∛2)`, where their
   obstruction vanishes.
9. **Squares versus cubes** (§5): three paragraphs.

Nothing very strong turned up: no candidate board, no curve of prize type.

## 1. Correction of Proposition 3.2 (composite exponents)

Recorded in `FRAMEWORK.md` §3: the restriction to prime `d` and Remark 3.2′.
- Lemma 3.1 holds for every `d`.
- Proposition 3.2, Remark 3.3, Proposition 3.4, Lemma 3.5 and the `κ` clause of Theorem 5.1 are stated
  for prime `d`.

Where primality enters: for prime `d` every non-zero relation has order `d`, so `N` is an `F_d`-vector
space. The component equations `Π x_c^{ã_c} = ε(a)θ_a` can then be normalised on a basis. For composite
`d`, a relation `a` of order `e < d` is `(d/e)·b`. The equation of the components involves `Π x^{b̃}`,
whose `e`-th power is `Π l^{b̃}`, so the class lives in `k*/k*^e`.
- *Check for `d = 3`:* `e = 3` for every non-zero relation, so the statements used in `CUBES.md` are
  unchanged: the obstruction classes of the Latin lines, of the conics K1 and K2, of the flex example
  and of the degree-3 curve, and the count "exactly one rational component when `κ = 1`".
- *Check for `d = 2`:* likewise unchanged.

*Status: correction found by an independent referee and accepted. The corrected composite statement is
not proved here, and nothing depends on it.*

## 2. The uncovered cases of the squares

Notation: `A` a set of seven cells, `X_A` its surface, `X̃_A` the resolution.
- For `c ∈ A`, `T = A ∖ {c}`, and `X̃_T` is the resolution of the six-cell surface, a K3 surface.
- For a plane curve `C`, `Y` is a component of its lift, `N(C)` its relation group and `κ` its
  obstruction map.

The three cases left open by Theorem P of `search/low-degree` are:
- (a) rational curves with three or four odd places that are not rational places over crossing points;
- (b) curves of geometric genus one with `B = 0`;
- (c) singular lifts with `Y² ≥ 0`.

### 2.1 Isolation

**Theorem I.** Let `k ∈ {7, 8, 9}` and let `{C_s}_{s∈S}` be an algebraic family of plane curves with
`S` irreducible of positive dimension and `C_s` not constant. Then for all but finitely many `s` (if
`dim S = 1`; outside a proper closed subset in general) every component of the lift of `C_s` to `X_A`
has geometric genus ≥ 2.

*Proof.* Otherwise the lifts of a one-parameter subfamily would give a non-constant family of curves of
geometric genus ≤ 1 covering `X̃_A`. Then `X̃_A` would be uniruled or covered by elliptic curves, so its
Kodaira dimension would be ≤ 1. But `X̃_A` is of general type (`K = H` big, `surfaces/invariants/`,
refereed). ∎ *Status: written proof (standard), unrefereed.*

So on `X_A` every curve of genus ≤ 1 is isolated and its `κ` is a single constant. Proposition 3.4 can
only be applied to families on surfaces covered by `X_A` (quotients, six-cell K3 surfaces), or to
families of curves of higher genus on `X_A`.

### 2.2 Reduction to families on six-cell K3 surfaces

**Proposition K3.** Let `C` be a plane curve whose lift `Y` to `X_A` has geometric genus 1.
- (i) For every `c ∈ A`, the image `Y_T` of `Y` on `X̃_T` has geometric genus ≤ 1.
- (ii) If `C̃` is rational, so that `B_A(C) = 4`, then `g(Y_T) = 1` for at least three cells `c`: those
  that are not the only odd cell at some branch place. If `C̃` has genus 1, so that `B = 0`, then
  `g(Y_T) = 1` for every `c`.
- (iii) Whenever `g(Y_T) = 1`, `Y_T` moves on the K3 surface `X̃_T`. So `C` is a member of a
  positive-dimensional family `{C_s}` of plane curves whose lifts to `X̃_T` have geometric genus ≤ 1.
  By Theorem I, `C` is one of the finitely many members whose lift to `X_A` still has genus 1.
- (iv) If `Y_T` is smooth, the family is the elliptic fibration `|Y_T|` of `X̃_T`.

*Proof.*
- (i) `Y → Y_T` is surjective.
- (ii) Removing the cell `c` removes exactly the branch places at which `c` is the only odd cell, so
  `B_T = B_A − #(such places)`. Four places can be "sole odd" for at most four cells, which leaves at
  least three of the seven with `B_T = 4`. Theorem C1 then gives genus 1. If `C̃` has genus 1 and
  `B = 0`, the lift to `X_T` is an unramified cover of `C̃`.
- (iii) On a K3 surface, an irreducible curve of arithmetic genus `p_a` has `Y_T² = 2p_a − 2 ≥ 0` when
  `p_a ≥ g = 1`. By Riemann–Roch, `h⁰(O(Y_T)) ≥ 2 + Y_T²/2 ≥ 2`, so `Y_T` moves.
- (iv) A smooth genus-one curve on a K3 surface spans a base-point-free elliptic pencil. ∎

*Status: written proof, unrefereed.*

**Consequence for the obstruction.** For such a family on `X̃_T`, Proposition 3.4 gives the class
function `Λ_a(s)` on the relations `a ∈ N_T` that persist in the family. The special member `C = C_{s₀}`
has `κ(a) = Λ_a(s₀)` on those relations, plus the classes of the relations involving `c`. A trivial
class therefore requires `s₀` to lie on the trivial-class cover `S'_T` of the family's base. The
families that matter can be enumerated on the sixteen six-cell K3 surfaces, where elliptic pencils are
plentiful, instead of on `X_A`, where nothing moves.

### 2.3 Theorem T4: conics tangent to four cell lines

**Theorem T4.** Let `Q = {a, b, c, e}` be four cells whose lines are in general position, i.e. all four
minors `det(v_x, v_y, v_z)` are non-zero, with `v = (1, i, j)`. For every smooth conic `C` over `Q` tangent
to the four lines:
- the set `Q` is a relation of `C` on every configuration containing `Q`;
- its obstruction class is

  `κ_Q(C) = λ_Q := det(a,b,c) · det(a,b,e) · det(a,c,e) · det(b,c,e)`   in `Q*/Q*²`,

  independent of `C`.

*Proof.* Tangency makes each of the four cell forms a constant times a square on `C`, so `Q` (even) is a
relation, and `κ_Q = κ_{ab}·κ_{ce}`. By Lemma T (`search/low-degree/PART2.md`, refereed),
`κ_{ab}κ_{ce} = 4(v_a^T N v_b)(v_c^T N v_e)` with `N = adj(M)`.
- Write `v_e = α v_a + β v_b + γ v_c` (Cramer: `α = det(e,b,c)/D`, `β = det(a,e,c)/D`,
  `γ = det(a,b,e)/D`, `D = det(a,b,c)`).
- In the basis `(v_a, v_b, v_c)`, `N' = P^T N P` has zero diagonal, because `a`, `b`, `c` are tangent.
  Write `N' = [[0, n₃, n₂], [n₃, 0, n₁], [n₂, n₁, 0]]`.
- Tangency to `e` reads `αβn₃ + αγn₂ + βγn₁ = 0`. Then `v_a^T N v_b = n₃` and
  `v_c^T N v_e = αn₂ + βn₁ = −αβn₃/γ`.
- So the product is `−αβγ⁻¹n₃² ≡ −αβγ`, and substituting Cramer's formulas gives `λ_Q` up to squares. ∎

*Status: written proof from the refereed Lemma T, unrefereed. Computer-algebra check:*
`four_tangents.py`:
- evaluates `l_a l_b l_c l_e` at a rational point of each census conic over `Q` with at least four tangent
  cells, which does not use Lemma T;
- compares the class with `λ_Q`: 15 conics, 41 (conic, four-set) pairs, all agree.

**Identification.** For a four-set `T` with no collinear triple, the del Pezzo class of `NS_T` has Galois
character `c_T = l_a(Q′)l_b(Q′)l_c(P′)l_d(P′)` with `P′ = l_a ∩ l_b`, `Q′ = l_c ∩ l_d`
(`exotic/second/REPORT.md` §2.1). By Cramer's rule this is the same product of four minors, so
**`λ_Q = c_T`**. Theorem T4 is the refinement F2 of Theorem F made explicit, and it extends F2 to *every*
conic tangent to the four lines, negative or not, of any genus.
- Distribution over the 78 four-sets: 50 trivial, 12 of class 3, 8 of class 6, 4 of class −2, 4 of
  class −3. This is the same as for `c_T`.
- Of the 15 census conics with four or more tangent cells, 4 contain a four-set with `λ_Q ≠ 1`, which
  explains their obstruction. The other 11 have `λ_Q = 1` for every tangent four-set, and are obstructed
  by their other relations (Lemma F at crossing places, or pair classes).

**Residual cover for `λ_Q = 1`.**
- The conics tangent to `Q` form the pencil of dual conics `N(s)` through the four dual points.
- By Lemma T, the pair classes are `κ_{ax}(s) = 2 det(N(s)) · v_a^T N(s) v_x`.
- `v_a^T N v_x` vanishes exactly at the degenerate member `{ax | rest}`. So the trivial-class locus `S'_Q`
  is a `(Z/2)²`-cover of the pencil branched at its three degenerate members: genus 0 (signature
  `(2, 2, 2)`).
- For all 50 four-sets with `λ_Q = 1` a rational parameter with all pair classes trivial was found
  (`four_tangents.py`). So `S'_Q ≅ P¹` over `Q`, and these families impose no obstruction through their
  tangent cells.

*Status: computer algebra (exact search).*

**What replaces Lemma F in case (a).** For a curve whose odd places are not rational crossing places, the
constants come from two sources.
- *Rank-one pieces met by the curve's class (F2 and T4).* If `e_T[Y] ≠ 0` for a relation `T ∈ N(C)`, then
  `κ_T` is a character of `NS_T`. That is forced, and it holds without negativity (the proof of F2 does not
  use it).
- *Families on the K3 surfaces (Proposition K3 with Proposition 3.4).* `κ` is the value of a class
  function on the family's base at the special member.

The 2-adic filter of Theorem L (refereed) then applies to the special member as before.

### 2.4 Case (b): genus-one curves with `B = 0`

**Proposition D.** Let `C` over `Q` have normalisation `E` of genus 1 with a rational point, and
`B(C) = 0` on `X_A`.
- Choose `c₀ ∈ A`, a basis `w₁, …, w_r` of the part of `W` coming from `Pic⁰(E)[2]`, and representatives
  `f_i ∈ Q(E)` with `div f_i = 2D_i`.
- A point `t ∈ E(Q)` that is smooth on `C` and off the arrangement lifts to a rational point of `X_A`
  iff
  - (i) `κ = 1`, a condition independent of `t`; and
  - (ii) `f_i(t) ∈ Q*²` for every `i`.
- The map `t ↦ (f_i(t))_i ∈ (Q*/Q*²)^r` is, up to a constant vector, the connecting homomorphism of the
  2-isogeny descent attached to the classes `D_i`.

So when `κ = 1`, the points of `C` carrying boards form a coset of a subgroup of finite index in `E(Q)`,
possibly empty. It is infinite iff it is non-empty and `rank E(Q) > 0`.

*Proof.* `t` lifts iff all `l_c(t)` lie in one square class (Proposition 3.2(c)). Write the ratios
`l_c/l_{c₀}` on `C` as `κ`-constants times products of the `f_i` and squares (Theorem 2.1(d)). For the
2-torsion classes `D_i`, `t ↦ f_i(t)` modulo squares is the classical descent map up to a constant
(Silverman, *AEC*, X.1). ∎ *Status: written proof (standard descent), unrefereed.*

*Use.* For case (b) the only constant is `κ`, and the arithmetic is a 2-descent on `E`. By
Proposition K3 these curves are special fibres of elliptic pencils of the six-cell K3 surfaces. The genus-one quartic
of Theorem Q (`search/low-degree`, classes 2, 3, 6) is of this type.

### 2.5 Case (c): `Y² ≥ 0`

**Proposition L.** Let `Y` on `X̃_A` have geometric genus ≤ 1 and `Y² ≥ 0`.
- If `h⁰(O(Y)) = 1`, then `Y` is defined over `K_A` (Theorem F′ of `exotic/second/PART2.md`), and its
  classes lie in `Γ_A`.
- Otherwise `Y` is a special member of the positive-dimensional linear system `|Y|`, whose general member
  has genus ≥ 2 (Theorem I). Proposition 3.4 applies to the plane images of the members. The
  trivial-class locus `S'_{|Y|}` is a Kummer cover of the parameter space, and `Y` has trivial class
  only if its parameter lies on `S'_{|Y|}(Q)`.
- For `Y² = 0`, `|Y|` is a pencil (Theorem M there).

*Status: written proof from the cited results, unrefereed.*

The genus-5 fibrations by lines through a triple point are the simplest such pencils. For them
`S' ≅ P¹` (§3). The census exception on `7h` (a genus-one conic lift with `Y² = 0`) is a special fibre of
a genus-5 fibration (`exotic/second/PART2.md` item 6).

## 3. Pulled-back fibrations: the pencils at triple points and the five fibrations of `7b`

**Proposition P.** Let `p` be a triple point of a seven-cell configuration `A`. Its three cells
`a, b, c` are a collinear grid triple with midpoint `b`, so `l_a + l_c = 2l_b`.
- The lines through `p` form a pencil whose general member lifts to `X_A` with genus 5, by Remark 2.3:
  `B = 5`.
- Its relation group is `N = {∅, ab, bc, ac}`, and
  `κ_{ab}(v) = l_a(v)l_b(v)`, `κ_{bc}(v) = l_b(v)l_c(v)` for the direction `v` of the line.
- The lines with trivial class are those with `(l_a(v), l_b(v), l_c(v)) = ε(x², y², z²)` and
  `x² + z² = 2y²`.
- This is a `(Z/2)²`-cover of the pencil branched at the three cell directions, of genus 0, with the
  rational point `x = y = z`. So it is `P¹` over `Q`, parametrised by
  `(x, y, z) = (m² − 2mn − n², m² + n², m² + 2mn − n²)`.

*Proof.*
- A generic line through `p` meets the other four cells in four distinct points.
- The odd places are `p` (cells `a, b, c`) and those four points.
- Relations must avoid the four simple cells and be even on `{a, b, c}`.
- On the line, `l_x = l_x(v)·L_p` with `L_p` vanishing at `p`. The genus follows from Corollary 2.2.

∎ *Status: written proof, unrefereed.*

**The five K3 fibrations of `7b`** (`surfaces/quotients/PART2.md` §3.2, `PART3.md` Theorem 17). Each is
the pencil `φ_u` of lines through a triple point `P1` of `7b`. In the quotient's coordinates:
- the base conic `w² = −u` is the trivial-class condition of the relation `{a1, a2}`;
- the square root of `g₁ = l_M/l_{a1}` is that of `{M, a1}`.

So the trivial-class locus of Proposition P is `{w² = −u, z² = g₁(w)}`. Modulo squares in `Q(w)`, the
class of `g₁` on the base is (`fibrations_7b.py`, exact):
- `2 − w²` in cases 1 and 5;
- `2(w² + 1)` in cases 2 and 3;
- `2w² − 1` in case 4.

Each `z² = class` is a conic with a rational point: Bremner's fibre, `w₀ = 289/205, 17/31, 289/23, 205/23,
17/25` in cases 1–5, lies on it, as it must by Proposition 3.2(c). Hence it is `≅ P¹`. In case 1 the normal
form of `surfaces/quotients/PART2.md` already parametrises it: the coordinate `p` there is `w`, and
`p = (a² − 2a − 1)/(a² + 1)`.

**Consequence.**
- In each of the five fibrations, infinitely many fibres have trivial obstruction class.
- Each such fibre lifts to `X_7b` as a curve of genus 5 defined over `Q`, the second root `g₂` being
  ramified. It carries finitely many rational points (Faltings).
- Rational boards of `7b` on these fibrations are the union, over the rational parameter of `S' ≅ P¹`,
  of the rational points of a family of genus-5 curves.
- The class `κ` imposes no restriction there. The low-genus objects in these fibrations are multisections
  that also kill the ramification of `g₂`. The quotients track found none among the sections and
  bisections it tested: branch numbers ≥ 6 and ≥ 16, `PART3.md` §1.3 and §2.

*Status: written proof plus the cited computations, unrefereed; the classes and Bremner's points are
computer algebra (exact).*

## 4. Cubes: the rank over `Q(∛2)`

`x³ + y³ = z³` (`y² = x³ − 432`) over `Q(∛2)` has Mordell–Weil rank 0 (Sage `rank_bounds` = (0, 0))
and torsion of order 6 (`fermat_cbrt2.sage`). Hence the conics K1, K2 of `CUBES.md` (Theorem K3), whose
obstruction class 2 dies over `Q(∛2)` and whose lift there is this curve, carry only finitely many
points over `Q(∛2)`. *Status: computer algebra.* The other cube item of this round (rational cubics and
quartics with at most three branch points) was dropped at the wind-down.

## 5. What the squares case has that the cubes case lacks, and conversely

**Squares have constants and a lattice.**
- The nine cell lines of the magic plane are not unimodular: their 3×3 minors take the values ±1, ±2,
  ±3, ±4. The exponent is even, so signs and the real place count.
- Every obstruction class found so far is a local constant:
  - a product of minors at a rational crossing place (Lemma F; Lemma 3.5 in general);
  - a minor-type constant at tangencies (Lemma T, and in families Theorem T4, where it equals the Galois
    character of a del Pezzo piece);
  - in all cases inside `⟨−1, 2, 3⟩` (Theorem F), and visible at 2.
- The surfaces are of general type, so curves of genus ≤ 1 are isolated and each class is one number.
- The Néron–Severi lattice, with its Galois characters, constrains those numbers piece by piece. The
  open question is a lattice-and-local problem about finitely many classes.

**Cubes have room and no constants.**
- The `K_{3,3}` arrangement is unimodular: every maximal minor is 0 or ±1. The exponent is odd, so no sign
  class and no real obstruction exists.
- The fourfold has no intersection form on curves, so the negative-curve principle and its field bounds
  are gone.
- In exchange, curves of genus ≤ 1 move in families. The obstruction class then varies, and by the family
  statement its trivial locus is a smaller Kummer cover. For the Latin lines that cover is the Fermat
  cubic.
- Trivial classes over `Q` occur (the rational quartic, three Fermat-normalised genus-one curves, Klein's
  family). What blocks them is global or comes from the base: Euler's theorem `x³ + y³ + z³ ≠ 0` on the
  zero-sum hyperplane, rank 0 of the Fermat cubic over `Q`, `Q(ζ_3)` and `Q(∛2)`, a base conic without
  real points, or degeneracy. Over quadratic fields with positive Fermat rank, the blocks disappear.

**Conversely: what each case could borrow.**
- The squares lack families on the surfaces themselves (Theorem I). Their families live one level down,
  on the six-cell K3 surfaces and on the quotients. There Proposition 3.4 applies, and its trivial-class
  loci are so far always rational:
  - the pencils at triple points;
  - the `λ_Q = 1` tangent families;
  - the five fibrations of `7b`.

  So for the squares the class is decided at the special member, a local question, while for the cubes it
  is decided by rational points on a curve of genus ≥ 1, a global one.
- The cubes lack a lattice that would make the special members visible. Their constraints come only from
  genus and from Diophantine geometry of Fermat type.

## State for resumption

**Complete.**
- `FRAMEWORK.md` with the prime-`d` correction (§3, Remark 3.2′).
- `CUBES.md`: lines, conics, `p_g`, general type, known curves.
- This note: Theorem I, Proposition K3, Theorem T4 with its check and residual covers, Propositions D,
  L and P, the `Q(∛2)` rank, and the comparison.
- All scripts listed below were run to completion and are exact.

**Half-done or not started.**
1. `general/scripts/cube_rational_curves.py` (rational cubics and quartics in the base of the cube
   fourfold whose cell forms vanish only at three points).
   - Written, **never run**: it was stopped in the queue at the wind-down.
   - It does not yet cover cells osculating the curve at a fourth point ("free osculating" cells), which
     make the conditions non-linear.
   - Run: `.venv/bin/python general/scripts/cube_rational_curves.py 3` (then `4`). Expect minutes for
     cubics; quartics may need the remote machine in batches.
2. Theorem T4 generalised to other tangency families: conics tangent to three cells and through a
   crossing; rational cubics with several tangencies. Compute the constant part of `Λ_a(s)` along each
   family; a non-trivial constant kills the whole family at once. Not started.
3. Proposition K3 made effective: enumerate the elliptic pencils of the sixteen six-cell K3 surfaces whose
   fibres are plane curves of low degree, together with their trivial-class covers `S'_T`, and find the
   special members where the seventh cell becomes even. This is the systematic route to cases (a) and (b).
   Not started.

**What I would do next and why.** Item 3. It is the only route that covers cases (a) and (b) completely:
- every genus-one curve on a seven-square surface is a special fibre of a six-cell K3 pencil;
- the pencils are classified by the K3 lattices, which the Picard track has;
- Theorem T4 and Proposition P show that the trivial-class covers of such pencils are computable in
  closed form.

**Rerun** (from the repository root; all exact):

| command | what | time |
|---|---|---|
| `.venv/bin/python general/scripts/four_tangents.py` | Theorem T4: `λ_Q` table, census check, residual covers; `data/four_tangents.json` | 1 min (plus queueing) |
| `.venv/bin/python general/scripts/fibrations_7b.py` | classes of `g₁` and Bremner's points for the five fibrations of `7b` | seconds |
| `sage general/scripts/fermat_cbrt2.sage` | rank and torsion of `x³ + y³ = z³` over `Q(∛2)` | 2 min |
| scripts of `FRAMEWORK.md` / `CUBES.md` | unchanged, see `REPORT.md` | |
