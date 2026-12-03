# Low-genus curves on Kummer covers of hyperplane arrangements: a general framework

Stage V of the project brief. This note states the general forms of three tools that the squares
project found for exponent 2, the plane and nine lines:

- the genus criterion and its square-class refinement (`search/low-degree/REPORT.md`, Theorem C1 and
  Proposition C2, refereed);
- the eigen-decomposition of cohomology (`surfaces/picard/REPORT.md`, Theorem E3);
- the principle that negative curves are defined over a small field (`exotic/second/REPORT.md`,
  Theorem F).

It states each tool for any exponent `d`, any dimension `n` and any arrangement, and says which parts
do not generalise. The test case, the fourfold of 3×3 semi-magic squares of cubes, is worked out in
[`CUBES.md`](CUBES.md).

Status labels are those of the repository README. Scripts are in `general/scripts/`, outputs in
`general/data/`.

## 0. Summary

| Ingredient | General statement | Status |
|---|---|---|
| Kummer cover `X_{A,d}` of `P^n` along `k` hyperplanes: complete intersection, singular locus, `K_X` | Lemma 1.1 | written proof, unrefereed (elementary) |
| Genus of every lifted component; components; branch points | Theorem 2.1 | written proof, unrefereed (generalises the refereed Theorem C1) |
| Which lifts have genus 0 or 1: the signature list for every `d` | Corollary 2.2 | written proof, unrefereed |
| Obstruction map `κ : N → k*/k*^d` and fields of definition of components, for **prime** `d` (with `μ_d ⊄ k` allowed: for `d = 3` over `Q`); for composite `d` the class of a relation of order `e` lives in `k*/k*^e` (Remark 3.2′) | Lemma 3.1, Proposition 3.2 | written proof, unrefereed (generalises the refereed Proposition C2); restricted to prime `d` after a referee's counterexample for `d = 4` |
| In a family of curves, the members with trivial `κ` are the rational points of a Kummer cover of the parameter space (`d` prime) | Proposition 3.4 | written proof, unrefereed |
| At a rational place over a point of the arrangement, `κ` is a product of maximal minors; this gives no obstruction for unimodular arrangements with odd prime `d` | Lemma 3.5 | written proof, unrefereed (generalises Lemma F of `search/low-degree/PART2.md`) |
| Decomposition of `H*` into pieces indexed by exponent vectors `a`, each depending only on the sub-arrangement `supp(a)`, the exponents and the resonant flats | Proposition 4.2 | written proof, unrefereed |
| Non-resonant pieces live in the middle degree, with dimension `\|e(M_T)\|` | Theorem 4.3 | proof by citation (Cohen–Dimca–Orlik), unrefereed |
| `h^{n,0}` of each piece through adjoint polynomials at the dense flats | Proposition 4.4 | written proof sketch, unrefereed; **checked exactly**: `p_g` = 7, 31, 111 for 7, 8, 9 squares, and 114 for the cube fourfold, confirmed independently |
| Negative curves on surfaces (`n = 2`, any `d`) are defined over the field of `NS` | Theorem 5.1 | written proof, unrefereed (the proof of Theorem F, unchanged) |
| Where that field comes from: maximal minors of the arrangement matrix; trivial for unimodular arrangements and odd `d` | Proposition 5.2 | written proof, unrefereed, for the classes listed there |
| `n ≥ 3`: the negative-curve principle does **not** generalise; a plane-by-plane version survives | §5.3 | analysis; counter-evidence from the cube fourfold |

What does not generalise, in one paragraph: for `n ≥ 3` there is no intersection form on curves. A
curve on a fourfold is not determined by its numerical class, and rigidity does not bound fields of
definition. The cube fourfold carries isolated curves of genus ≤ 1 over `Q(√3)`, `Q(√5)`, `Q(√21)` and
`Q(∛2)`. No field of the form `Q(ζ_3)(Γ^{1/3})` contains all of them (§5.3). What survives is Theorem 5.1
applied to the surface over each plane, and the recursive structure of families (Proposition 3.4).
For a family of curves, Proposition 3.4 plays the role that negativity plays for isolated curves.

## 1. Setting

Work over an algebraically closed field `F` of characteristic 0 (later `F = Q̄`). Let `V = F^{n+1}`.
An **arrangement** is a family `A` of `k` linear forms `l_c ∈ V*`, pairwise non-proportional and
spanning `V*`, so the hyperplanes `H_c = {l_c = 0} ⊂ P^n` have no common point. Fix an exponent
`d ≥ 2` and a primitive `ζ ∈ μ_d`.

- `G = μ_d^A / μ_d` (diagonal) `≅ (Z/d)^{k−1}`. Its character group is
  `X(G) = {a ∈ (Z/d)^A : Σ a_c = 0}`; write `a(g) = Π g_c^{a_c}`.
- For `U ⊆ A` let `e_U ∈ G` be the class of `(ζ^{[c∈U]})_c`.
- `Φ : P^n → P^{k−1}`, `y ↦ (l_c(y))_c`, is a linear embedding (the forms span `V*`) with image `Λ`.
  The `d`-th power map `ψ_d(x) = (x_c^d)` is a `G`-Galois cover of `P^{k−1}`.
- **The Kummer cover** is `X = X_{A,d} = ψ_d^{−1}(Λ) = {x : x_c^d = l_c(y) for all c, for some y}`, with
  `π = Φ^{−1} ∘ ψ_d : X → P^n`. It is `G`-Galois and étale over `P^n ∖ ∪ H_c`.
- A **flat** is an intersection of hyperplanes of `A`. For a flat `F` put `A_F = {c : F ⊂ H_c}`. `F` is
  **dense** when the restriction of the matroid of `A` to `A_F` is connected.

**Lemma 1.1.** (a) `X` is the complete intersection of the `k − n − 1` hypersurfaces
`Σ_c ρ_c x_c^d = 0`, where `ρ` runs through a basis of the relation space
`R = {ρ ∈ F^A : Σ ρ_c l_c = 0}`. It is irreducible and normal of dimension `n`, and
`ω_X = O_X(d(k − n − 1) − k)`.
(b) A point `x ∈ X` is smooth if and only if the forms `{l_c : x_c = 0}` are linearly independent. So
`X` is singular exactly over the flats with dependent `A_F`, all of codimension ≥ 2.

*Proof.* `x ∈ ψ_d^{−1}(Λ)` iff `(x_c^d)` satisfies the linear equations of `Λ`, which are the relations
`ρ`; so `X` is cut out by the stated equations.
- (b) The Jacobian matrix has rows `(d ρ_c x_c^{d−1})_c`. Its rank is the rank of `R` restricted to the
  coordinates with `x_c ≠ 0`. That rank is `dim R` iff no non-zero relation is supported on
  `Z = {c : x_c = 0}`, i.e. iff `{l_c}_{c∈Z}` is independent.
- A minimal dependent set has at least 3 elements, since the forms are pairwise non-proportional. Its
  flat therefore has codimension ≥ 2, and `π` is finite, so `Sing X` has codimension ≥ 2 in `X`.
- `π` is finite, so `dim X = n` and the `k − n − 1` equations form a regular sequence. A complete
  intersection that is regular in codimension one is normal (Serre's criterion).
- A positive-dimensional complete intersection is connected; normal and connected gives irreducible.
- `ω_X` follows by adjunction. ∎

*Status: written proof, unrefereed (elementary).*

**The four classical problems as members of the family.** The cell forms of the magic layout are
`m + iS + jD`. Through the additive-grid reindexing of `prior/cubes/REPORT.md`, a 3×3 semi-magic square
is the same as an additive grid `M_rs = P_r + Q_s`. Its nine cell forms define the graphic arrangement of
the complete bipartite graph `K_{3,3}` in `P^4` (`CUBES.md` §1).

| problem | `d` | `n` | arrangement | `k` | `ω_X` | arithmetic status |
|---|---|---|---|---|---|---|
| magic squares, 7 / 8 / 9 square cells | 2 | 2 | nine lines `m + iS + jD` | 7 / 8 / 9 | `O(1)` / `O(2)` / `O(3)` | open (one 7-square example known) |
| magic squares of cubes | 3 | 2 | same nine lines | 9 | `O(9)` | impossible: the centre gives `x³ + z³ = 2y³` |
| semi-magic squares of squares | 2 | 4 | `K_{3,3}` graphic | 9 | `O(−1)` | parametric families known (Lucas 1876) |
| semi-magic squares of cubes | 3 | 4 | `K_{3,3}` graphic | 9 | `O(3)` | open (multimagie.com enigma 3) |

The sign of `K_X` agrees with what is known in every row, as Lang's conjectures predict. This is a
sanity check, not a theorem.

## 2. The genus criterion

Let `C ⊂ P^n` be an integral curve contained in no `H_c`.
- A cell form that vanishes identically on `C` gives a zero entry; drop it and replace `A` by the
  remaining forms, which still have no common zero on `C`.
- Let `ν : C̃ → C` be the normalisation and `K = F(C)`.
- For `P ∈ C̃` let `v_P(l_c)` be the order at `P` of the section `ν*l_c` of `ν*O(1)`. Then
  `min_c v_P(l_c) = 0`.
- The **Kummer map** `X(G) → K*/K*^d` sends `a` to the class of `Π l_c^{ã_c}`, for any integral lift `ã`
  with `Σ ã_c = 0`. This is a rational function, and changing the lift changes it by a `d`-th power.
- `W` is its image and `N` its kernel. So `W ≅ X(G)/N`, and `N` is the group of *relations*: exponent
  vectors whose monomial is a `d`-th power on `C`.
- The **inertia element** at `P` is `g_P ∈ G`, the class of `(ζ^{v_P(l_c)})_c`. Its order is
  `e_P = d / gcd(d, v_P(l_c) : c ∈ A)`.

**Theorem 2.1.**
(a) `π^{−1}(C)` has exactly `d^{k−1}/|W|` irreducible components, permuted transitively by `G`. The
stabiliser of each is `H = N^⊥ ≅ Hom(W, μ_d)`. Each component is birational to the smooth projective
curve `Y` with `F(Y) = K(w^{1/d} : w ∈ W)`, an abelian Galois cover of `C̃` with group `H` and degree
`|W|`.
(b) `Y → C̃` is branched exactly at the points `P` where some cell form vanishes to an order not
divisible by `d`. The inertia group there is `⟨g_P⟩`, of order `e_P`.
(c) `2g(Y) − 2 = |W| · (2g(C̃) − 2 + Σ_P (1 − 1/e_P))`.
(d) The kernel of `W → Div(C̃) ⊗ Z/d`, `w ↦ div(w) mod d`, embeds in `Pic⁰(C̃)[d]`. In particular
`W` is the group generated by the divisors mod `d` when `C̃` is rational.

*Proof.*
- (a) `π` is finite, and flat because `X` is Cohen–Macaulay over the regular `P^n`. So every component
  of `π^{−1}(C)` dominates `C`, and the components correspond to the factors of the generic fibre
  `K ⊗ F(X) = ⊗_c K[y_c]/(y_c^d − f_c)`, `f_c = l_c/l_{c_0}`. This étale algebra is a `G`-torsor over `K`.
  By Kummer theory (`μ_d ⊂ F`), it is induced from the subgroup `Gal(L/K) ≅ Hom(W, μ_d)`,
  `L = K(W^{1/d})`. Hence it is a product of `|G|/|W|` copies of `L`. An element `g` fixes the component
  `{Π x_c^{ã_c} = ε(a) θ_a, a ∈ N}` iff `a(g) = 1` for all `a ∈ N`.
- (b) In the completion `F((z))` at `P` every unit is a `d`-th power, so `F((z))*/d = ⟨z⟩ ≅ Z/d`. The
  image of `W` is generated by the classes `Σ ã_c v_P(l_c)`. These generate the subgroup of `Z/d`
  generated by the differences `v_P(l_c) − v_P(l_{c'})`, of order `e_P` because some `v_P(l_c) = 0`. The
  local extension is `F((z^{1/e_P}))`, and its Galois group acts on `x_c = l_c^{1/d}` through `g_P`.
- (c) Riemann–Hurwitz (tame ramification in characteristic 0).
- (d) If `div w = dD`, then `D ∈ Pic⁰[d]`. If `D = div h`, then `w/h^d` is a constant, hence a `d`-th
  power. ∎

*Status: written proof, unrefereed. For `d = 2`, `n = 2` it is Theorem C1 of `search/low-degree`
(refereed), with `r = dim_{F_2} W`.*

**Corollary 2.2 (lifts of genus ≤ 1).** Write `B` for the number of branch points and
`(e_P)` for the signature.
1. If `g(C̃) ≥ 2`, then `g(Y) ≥ 2`.
2. If `g(C̃) = 1`, then `g(Y) ≤ 1` iff `B = 0`, i.e. `d | v_P(l_c)` for all `P` and `c`. Then
   `Y → C̃` is étale and `W ↪ Pic⁰(C̃)[d] ≅ (Z/d)²` via `w ↦ div(w)/d`.
3. If `C̃ ≅ P¹`:
   - `g(Y) = 0` iff one of:
     - `W = 0` (then `B = 0`);
     - `B = 2`, `W ≅ Z/e` and `e_{P₁} = e_{P₂} = e`;
     - signature `(2,2,2)` with `W ≅ (Z/2)²`.
   - `g(Y) = 1` iff `(signature, W)` is one of:
     - `(2,2,2,2)`, `W ∈ {Z/2, (Z/2)², (Z/2)³}`;
     - `(3,3,3)`, `W ∈ {Z/3, (Z/3)²}`;
     - `(2,4,4)`, `W ∈ {Z/4, Z/4 × Z/2}`;
     - `(2,3,6)`, `W = Z/6`.

   In every case the exponent of `W` divides `d`.

Hence:
- `d = 2`: genus ≤ 1 needs `B ≤ 4`. This is Theorem C1(d).
- `d = 3`: genus 0 needs `B ∈ {0, 2}`, and genus 1 needs `B = 3` with `|W| ∈ {3, 9}`.
- `d` prime to 6: genus 1 never occurs over a rational base, and genus 0 needs `B ∈ {0, 2}`.

*Proof.*
- The action of `H ≅ W` on `Y` is faithful, with quotient `C̃`.
- Parts 1 and 2 follow from (c) and (d).
- Genus 0: the finite abelian subgroups of `PGL₂` are cyclic, with 2 fixed points of full stabiliser,
  or the Klein four-group, with 3 orbits with stabiliser `Z/2`.
- Genus 1: `H ∩ (translations) = T` and `H/T` is cyclic of order `m ∈ {2,3,4,6}`, since `Y/H` is
  rational. A translation commutes with an automorphism `[ζ_m]` iff it lies in `ker(1 − ζ_m)`, of order
  4, 3, 2, 1. So `H ≅ Z/m × T` with `T` in that kernel. The quotient `(Y/T)/[ζ_m]` has the standard
  signature. ∎

*Status: written proof, unrefereed.* For `d = 3` the list reproduces the numerical types found by hand
in the owner's earlier cube attack (`prior/cubes/REPORT.md`, methods item 3): root genus 0 with
`(e, n) ∈ {(1,0), (3,2)}`, root genus 1 with `(3,3), (9,3)`.

**Remark 2.3 (lines).** A line `ℓ ⊄ H_c` meets `H_c` once, transversally. So `B(ℓ)` is the number of
distinct points of `ℓ ∩ ∪H_c`, every `e_P = d`, `|W| = d^{B−1}`, and
`g = 1 + d^{B−1}(B(d−1) − 2d)/(2d)`.
- `d = 2`: this gives `1 + 2^{B−3}(B − 4)`, which is Proposition 7.1 of `surfaces/invariants/`.
- `d = 3`: `B = 2, 3, 4` give `g = 0, 1, 10`.

**Remark 2.4 (warning, from the refereed correction in `reviews/surfaces-invariants-part2/`).** On a
curve of positive genus, "every vanishing order is divisible by `d`" does not make `l_c/l_{c'}` a
constant times a `d`-th power. The divisor divided by `d` can be a non-trivial `d`-torsion class; it is
one in the Fermat example of `CUBES.md` §5. Track `W`, not its divisor image.

## 3. Fields of definition and obstruction classes

Let `k₀ ⊂ F = Q̄` be the field of definition of the arrangement and of `C`, with `C` geometrically
integral. The group `G` is defined over `k₀` as a group scheme. When `μ_d ⊄ k₀` (for example `d = 3`,
`k₀ = Q`), Galois acts on `G(F)` through the cyclotomic character.

**From Proposition 3.2 on, `d` is prime.** The project uses only `d = 2` and `d = 3`. For composite `d`
the statements below are false as written; Remark 3.2′ gives the counterexample and the corrected
class. Lemma 3.1 holds for every `d`.

**Lemma 3.1 (obstruction map).** For `a ∈ N` with integral lift `ã`, `Σ ã_c = 0`:
`Π l_c^{ã_c} = κ_a h_a^d` with `κ_a ∈ k₀*` and `h_a ∈ k₀(C)*`. The class `κ(a) ∈ k₀*/k₀*^d` depends only
on `a`, and `κ : N → k₀*/k₀*^d` is a homomorphism, the **obstruction map** of `C`.

*Proof.*
- `f = Π l^{ã} ∈ k₀(C)` and `f = h^d` with `h ∈ F(C)`. For `σ ∈ Gal(F/k₀)`, `σ(h) = ξ_σ h` with
  `ξ ∈ Z¹(Gal, μ_d)`.
- By Hilbert 90, `H¹(k₀, μ_d) = k₀*/k₀*^d`, so `ξ_σ = σ(β)/β` with `β^d = κ ∈ k₀*`. Then `h/β` is
  Galois-invariant, hence lies in `k₀(C)` (geometric integrality), and `f = κ(h/β)^d`.
- Independence of the choices: if `κ h^d = κ' h'^d`, then `(h'/h)^d ∈ k₀*`. So `h'/h` is algebraic over
  `k₀` inside `k₀(C)`, hence lies in `k₀`. ∎

**Proposition 3.2 (components and rational points; `d` prime).**
(a) If `μ_d ⊂ k₀`, every component of `π^{−1}(C)` has field of definition exactly
`k₀(κ(a)^{1/d} : a ∈ N)`, and Galois permutes the components by the Kummer characters. If `κ = 1`,
all components are defined over `k₀` and are `k₀`-isomorphic through `G`.
(b) In general a component defined over `k₀` exists iff `κ = 1`. Then the components defined over `k₀`
correspond to the homomorphisms `N → μ_d(k₀)`.
- For `k₀ = Q` there are `2^{dim N}` such components when `d = 2`, and **exactly one** when `d` is odd.
- When `κ ≠ 1`, the component `Y_ε` below is defined over `k₀(ε(a) κ_a^{1/d} : a ∈ N)`, and all
  components over `k₀(μ_d, κ(N)^{1/d})`.

(c) Let `t ∈ C(k₀)` be a smooth point of `C` with all `l_c(t) ≠ 0`.
- `t` lifts to `X(k₀)` iff all `l_c(t)` lie in one class of `k₀*/k₀*^d`.
- If it lifts, then `κ(a)` is the class of `Π l_c(t)^{ã_c}`, which is 1.
- So if `κ ≠ 1`, no point of `X(k₀)` lies over a smooth point of `C` off the arrangement.

(d) If `d` is odd, every real number is a `d`-th power. `X(R) → P^n(R)` is onto for every real
embedding, and no obstruction class has a sign part. If `d` is even, the real place can obstruct
(class `−1`).

*Proof.*
- (a), (b): fix `θ_a = κ_a^{1/d} h_a` multiplicatively on a basis of `N`. The components are
  `Y_ε = {Π x_c^{ã_c} = ε(a) θ_a}`, `ε ∈ Hom(N, μ_d)`, and `σ(Y_ε) = Y_{σ∘ε · χ_σ}` with
  `χ_σ(a) = σ(κ_a^{1/d})/κ_a^{1/d}`.
  - A component is fixed by all `σ` iff `ε(a) κ_a^{1/d} ∈ k₀` for all `a`. This forces
    `κ_a ∈ k₀*^d`.
  - When `κ = 1`, `ε` must be Galois-fixed, so `ε(a) ∈ μ_d(k₀)`.
- (c): if `x_c^d = λ l_c(t)`, then `Π l_c(t)^{ã_c} = (Π x_c^{ã_c})^d`. At the smooth point `t`, `h_a` is
  a unit, so `κ_a = (Π x_c^{ã_c}/h_a(t))^d`. The converse is immediate.
- (d) is clear. ∎

*Status: written proof, unrefereed. For `d = 2`, `n = 2`, `k₀ = Q` it is Proposition C2 of
`search/low-degree` (refereed).* The proof uses primality in one place: `N` is then an
`F_d`-vector space, every non-zero relation has order `d`, and the `θ_a` can be fixed multiplicatively on
a basis.

**Remark 3.2′ (composite `d`; correction found by a referee).** For composite `d`, part (b) is false.
- *Counterexample:* `d = 4`, the coordinate arrangement `x, y, z` of `P²`, `C = (1 : −t² : 1 + t)`.
  - The only non-zero relation is `a = (2, 2, 0)`, of order 2, with `Π l^{ã} = y²/x² = t⁴` and
    `κ(a) = 1` in `Q*/Q*⁴`.
  - Yet `x_1⁴ = −t² x_0⁴` forces `(x_1/x_0)² = ±i·t`, so no component is defined over `Q`.
- *Corrected class:* a relation `a` of order `e` can be written `a = (d/e)·b` with `b ∈ (Z/d)^A`,
  `Σ b_c ≡ 0 (mod e)`. Take an integral lift `b̃` with `Σ b̃_c = 0`. Then `Π l^{b̃}` is an `e`-th power over
  `Q̄`, and its class in `k₀*/k₀*^e` (Lemma 3.1 with `e` in place of `d`) is the obstruction carried by
  `a`. In the example `Π l^{b̃} = −t²`, of class `−1` in `Q*/Q*²`.
- With these classes the arguments of this section go through. They are not needed in the project, and
  no statement below is made for composite `d`.
- For `d = 3` every non-zero relation has order 3, so `e = d` and nothing changes. All `d = 3`
  statements of `CUBES.md` and `PART2.md` were checked against the corrected version: they only use
  Proposition 3.2 with `d = 3`, Remark 3.3 and Lemma 3.5 with `d = 3`.

**Remark 3.3 (computing `κ`).**
- If `C` is rational with a parametrisation over `k₀`, factor `l_c(s,t) = λ_c Π_P φ_P^{v_P(c)}` over
  `k₀`, with monic irreducible `φ_P`. Then `κ(a) = Π λ_c^{ã_c}` mod `d`-th powers.
- If `C` has one smooth `k₀`-point `t` off the arrangement, then `κ(a)` is the class of
  `Π l_c(t)^{ã_c}`, by the argument of (c).

**Proposition 3.4 (families: the trivial-obstruction locus is a Kummer cover; `d` prime).** Let `C_s`, `s ∈ S`, be
a family of curves over `k₀` on a variety `S`. Suppose that over a dense open `S°` the branch pattern and
`N` are constant, and that the leading constants of Remark 3.3 are regular functions `λ_c(s)`. Put
`Λ_a(s) = Π λ_c(s)^{ã_c}`. Then `{s ∈ S°(k₀) : κ(C_s) = 1}` is the image of `S'(k₀)`, where
`S' = {z_a^d = Λ_a(s), a in a basis of N} → S°`. When `S` is a projective space and the `λ_c` are linear
forms, as for families of lines through prescribed flats, `S'` is again a Kummer cover of an
arrangement, and Theorem 2.1 applies to it.

*Proof.* Remark 3.3, fibre by fibre. ∎ *Status: written proof, unrefereed.*

This is the recursive structure of the method. The arithmetic of a family of low-genus curves is
governed by a smaller Kummer cover attached to the same arrangement. The example that matters
(`CUBES.md` §3): for the only non-degenerate family of low-genus lines on the cube fourfold, `S'` is the
Fermat cubic, and Euler's case of Fermat's Last Theorem is exactly the statement that the family has no
non-degenerate rational member with trivial obstruction.

**Isolated curves versus families.** On a surface of general type, curves of genus ≤ 1 cannot move: a
moving family would sweep the surface. So on the seven-, eight- and nine-square surfaces every
low-genus curve is isolated, and its `κ` is one constant class. On the cube fourfold, also of general
type, families exist: they sweep surfaces that are not of general type, which Lang's conjecture
allows. There `κ` varies, and Proposition 3.4 converts the obstruction into a global question about
rational points.

**Lemma 3.5 (constants at a flat; `d` prime).** Let `P` be a `k₀`-rational place of `C̃` lying over a point `p`,
and let `a ∈ N` be supported on cells that do not vanish at `p` (`a_c = 0` for `c ∈ A_p`). Then `κ(a)`
is the class of `Π_c l_c(p)^{ã_c}` (scale-invariant because `Σ ã_c = 0`). If `p` is a point of the
arrangement (a flat of dimension 0), the values `l_c(p)` are maximal minors `det(v_{c₁}, …, v_{c_n}, v_c)`
of the arrangement matrix.

*Proof.* `Π l_c^{ã_c} = κ_a h_a^d`. The left side is a unit at `P` with value `Π l_c(p)^{ã_c}`, so
`ord_P h_a = 0`, and `h_a(P) ∈ k₀*` because `P` is `k₀`-rational. For the minors, use Cramer's rule at
`p = ∩_{i ≤ n} H_{c_i}`. ∎

*Status: written proof, unrefereed.* For `d = 2`, `n = 2` this is Lemma F of `search/low-degree/PART2.md`
(refereed: `reviews/low-degree-part2/`) and Proposition 4 of `seven/campedelli/REPORT.md`, found there
independently. There the values are
3×3 grid determinants and the classes lie in `⟨−1, 2, 3⟩`, all non-trivial in `Q₂*/Q₂*²`. That is the
2-adic mechanism behind every known obstruction on the seven-square surfaces. Two consequences:
- for a **unimodular arrangement and odd `d`**, every such constant is `±1`, a `d`-th power, so this
  mechanism produces no obstruction at all;
- for `n ≥ 3`, most places of a curve lie over positive-dimensional flats, where the values vary.

Both apply to the cube fourfold (`CUBES.md` §6).

## 4. The eigen-decomposition of cohomology

Let `Ŷ → P^n` be the minimal wonderful model of `A` (De Concini–Procesi): blow up the dense flats of
codimension ≥ 2 in order of increasing dimension. The total transform of `∪H_c` is a simple normal
crossing divisor `D = Σ L̃_c + Σ_F E_F`, with `F` running over the dense flats. Let `X̂` be the
normalisation of `Ŷ` in `F(X)`. It maps properly and birationally onto `X`.

**Lemma 4.1.**
(a) `X̂ → Ŷ` is a `G`-cover branched along `D`, with inertia `⟨e_c⟩` along `L̃_c` and `⟨e_{A_F}⟩`
along `E_F`.
(b) `X̂` has only abelian quotient singularities, so it is `Q`-factorial with rational singularities.
It is smooth over a point lying on `D₁, …, D_r` iff the inertia generators of the `D_i` are independent
in `G` (generate a subgroup of order `Π |⟨g_i⟩|`).

*Proof.*
- `l_c` vanishes to order one along `L̃_c` and along `E_F` for `c ∈ A_F`, and to order 0 along the other
  components. Since `x_c^d = l_c`, a loop around a component multiplies `x_c` by `ζ^{ord}`.
- Locally `D` is `{u₁⋯u_r = 0}`, and the normalisation of an abelian cover branched there is a quotient
  of a smooth cover `u_i = v_i^{e_i}` by a finite abelian group (Pardini 1991, §1). ∎

For `n = 2` and the squares this is Lemma E1 of `surfaces/picard/`, where `X̂` is already smooth.

**Proposition 4.2 (decomposition).** `H*(X̂, C) = ⊕_{a ∈ X(G)} H*(X̂)_a`, and
`H*(X̂)_a ≅ H*(Ŷ, j_!L_a) = H*_c(U_a, L_a)`. Here:
- `U_a = Ŷ ∖ D_a`;
- `D_a` is the union of the components on which `a` is non-trivial on the inertia: the `L̃_c` with
  `a_c ≠ 0`, and the `E_F` with `Σ_{c ∈ A_F} a_c ≢ 0 (mod d)`;
- `L_a` is the rank-one local system with monodromy `ζ^{a_c}` around `L̃_c` and `ζ^{Σ_{A_F} a_c}` around
  `E_F`.

The `a`-piece depends only on:
- the sub-arrangement `A_T`, `T = supp(a)`;
- the exponent vector `a|_T`;
- which flats are **resonant** (`Σ_{A_F} a_c ≡ 0`, or `A_F ∩ T = ∅`).

*Proof.*
- `f : X̂ → Ŷ` is finite, so `H*(X̂) = H*(Ŷ, f_*C)` and `f_*C = ⊕_a V_a`.
- The stalk of `f_*C` at `y` is `C[G/I_y]`, where `I_y` is generated by the inertia of the components
  through `y`. Its `a`-part is `C` if `a|_{I_y} = 1` and `0` otherwise.
- Hence `V_a` is a rank-one local system on `U_a`, extended by zero. As `Ŷ` is compact,
  `H*(Ŷ, j_!) = H*_c(U_a)`. ∎

*Status: written proof, unrefereed. For `n = 2`, `d = 2` this is Proposition E2 / Theorem E3 of
`surfaces/picard/`.* There:
- the `T`-pieces with `|T| = 6` are the anti-invariant parts of six-line K3 surfaces;
- those with `|T| = 2, 4` come from node curves and del Pezzo classes, i.e. from resonant exceptional
  divisors with `A_F ∩ T = ∅`.

**Theorem 4.3 (non-resonant pieces).** Let `a` have support `T`, and let `M_T = P^n ∖ ∪_{c∈T} H_c`.
Suppose that for every flat `F` of `A` with `A_F ∩ T ≠ ∅` one has `Σ_{c ∈ A_F} a_c ≢ 0 (mod d)`. Then
`H*(X̂)_a = H*_c(M_T, L_a) ⊕ E_a`, where:
- `E_a` is spanned by classes supported on the exceptional divisors `E_F` with `A_F ∩ T = ∅`
  (blow-up terms over flats lying generically in `M_T`);
- `H*_c(M_T, L_a) = H^n_c(M_T, L_a)` has dimension `|e(M_T)|`, the absolute value of the reduced
  characteristic polynomial of `A_T` at 1.

*Proof sketch.*
- Under the hypothesis, `U_a = Ŷ ×_{P^n} M_T`, a sequence of blow-ups of `M_T` along smooth centres
  over which `L_a` is pulled back. The blow-up formula gives the term `E_a`.
- The monodromy of `L_a` around every dense edge of `A_T` is non-trivial. By Cohen–Dimca–Orlik
  (Ann. Inst. Fourier 53 (2003), Thm. 1; earlier Esnault–Schechtman–Viehweg 1992 and
  Schechtman–Terao–Varchenko 1995), `H^i(M_T, L) = 0` for `i ≠ n`, with `dim H^n = |e(M_T)|`.
- `Rj_* = j_!` across those divisors, so `H*_c = H*`.

*Status: proof by citation, unrefereed.*

**Proposition 4.4 (holomorphic `n`-forms of a piece).** Let `μ_c = ã_c/d` with `ã_c ∈ {0, …, d−1}`,
`s(a) = Σ μ_c`, and for a dense flat `F` of codimension `r ≥ 2` put `λ_F = Σ_{c ∈ A_F} μ_c`. Then

  `h^{n,0}(X̂)_a = dim { P ∈ Sym^{s(a)−n−1} V* : mult_F(P) ≥ ⌊λ_F⌋ − r + 1 for every dense flat F }`.

These are the forms `P(y) · Ω / Π l_c^{μ_c}`, `Ω = Σ (−1)^i y_i dy₀ ∧ … ∧ dŷ_i ∧ … ∧ dy_n`, in the
eigenspace on which `G` acts through the character dual to `a`.

*Proof sketch.*
- Such a form is `G`-semi-invariant and homogeneous of degree 0 iff `deg P = s(a) − n − 1`. Every
  semi-invariant holomorphic form in that eigenspace has this shape.
- A form on a normal cover is holomorphic on `X̂` iff its order along each branch divisor of `Ŷ` is
  `> −1`. On quotient singularities forms extend from the smooth locus.
- Along `L̃_c` the order is `−μ_c > −1`.
- Along `E_F` the order is `mult_F(P) + (r − 1) − λ_F`, because `Ω` vanishes to order `r − 1` on the
  exceptional divisor of a codimension-`r` blow-up.
- `> −1` is equivalent to the stated inequality (Esnault–Viehweg, *Lectures on vanishing theorems*, §3
  for cyclic covers; Pardini 1991 for abelian covers). ∎

*Status: written proof sketch, unrefereed. Exact checks* (`general/scripts/eigen_pieces.py`, seconds):
- all eight seven-square, three eight-square and the nine-square configurations give `p_g` = 7, 31,
  111, the refereed values of `surfaces/invariants/`. There the flat conditions are vacuous: at a
  triple point `λ ≤ 3/2`;
- for the cube fourfold the formula gives **`p_g = 114`**, against `h⁰(ω_X) = 161`;
- an independent computation confirms 114: the rank of the evaluation of all cubic monomials at the 54
  non-canonical points of `X` is 47, and `161 − 47 = 114` (`cube_pg_check.sage`, exact over
  `Q(ζ_3)`; `CUBES.md` §1.3);
- the semi-magic squares-of-squares fourfold gives `p_g = 0`, as it must for `K_X = O(−1)`.

**Galois action on the pieces.** `Gal(Q̄/Q)` commutes with `G` when `d = 2`, so it preserves each piece;
that is what Theorem F and its refinement F2 use. For `d ≥ 3`, `σ` maps the `a`-piece to the
`u_σ a`-piece, where `u_σ ∈ (Z/d)*` is the cyclotomic character. Over `Q` only the orbits
`{u a : u ∈ (Z/d)*}` are rational. For `d = 3` these are the pairs `{a, −a}`, exchanged by complex
conjugation.

## 5. Negative curves and small fields

### 5.1 Surfaces: Theorem F for every exponent

**Theorem 5.1.** Let `n = 2`, let `X̃` be a smooth projective model of `X_{A,d}` defined over `k₀`, and
let `K_A ⊂ Q̄` be a field such that `Gal(Q̄/K_A)` acts trivially on `NS(X̃_{Q̄}) ⊗ Q`. Then:
- every irreducible curve `Y ⊂ X̃_{Q̄}` with `Y² < 0` is defined over `K_A`, and so is its plane image;
- if `C` is a plane curve over `k₀` whose lift components are negative, then every component is
  defined over `k₀K_A`. For prime `d`, `κ(N)` lies in the kernel of
  `k₀*/k₀*^d → (k₀K_A)*/(k₀K_A)*^d`.

*Proof.* For `σ ∈ Gal(Q̄/K_A)`, `[σY] = [Y]` in `NS ⊗ Q`, which is enough for intersection numbers. If
`σY ≠ Y`, then `0 ≤ Y·σY = Y² < 0`, a contradiction. A Galois-stable subvariety descends. The
statement on `κ` follows from Proposition 3.2 (`d` prime). ∎

*Status: written proof, unrefereed. This is the proof of Theorem F of `exotic/second/`, with no use of
`d = 2` and no need for `NS` to be torsion-free.*

### 5.2 Where `K_A` comes from

**Proposition 5.2.** Let the arrangement be defined over `k₀`, with coefficient vectors `v_c`. The
following classes in `NS(X̃) ⊗ Q` are defined over `k₀(ζ_d)` adjoined the `d`-th roots of ratios of
maximal minors `det(v_{c₁}, …, v_{c_{n+1}})` of the arrangement matrix:
(i) the components over the exceptional divisor of a multiple point `p`;
(ii) the components of the lift of a line through two multiple points.

*Proof.* At `p = ∩_{i ≤ n} H_{c_i}` one has `l_c(p) = det(v_{c₁}, …, v_{c_n}, v_c)` up to a common
factor (Cramer). The points and curves over `p` have coordinates `x_c = (l_c(p))^{1/d}` up to `μ_d`.
For a line through `p` and `q`, the leading constants of Remark 3.3 are such values. ∎

*Status: written proof, unrefereed.* For the 3×3 grid of the squares the minors lie in
`{0, ±1, ±2, ±3, ±4}`, which is Proposition W of `exotic/second/`.

Consequences:
- **A unimodular arrangement with odd `d`** has all minors in `{0, ±1}`, and `±1` are `d`-th powers.
  For those arrangements the classes (i) and (ii) are defined over `k₀(ζ_d)`. Graphic arrangements,
  among them `K_{3,3}`, are unimodular.
- What remains is the algebraic part of the pieces with `h^{2,0} > 0`. Their fields of definition are
  not predicted by the arrangement. An example is the conic over `Q(√3)` in the `6p` pieces of the
  squares.

### 5.3 Dimension `n ≥ 3`: what does not generalise, and what survives

1. **No intersection form on curves.** For `n ≥ 3` a curve has no self-intersection, numerical
   classes of curves typically contain moving families, and no Hodge-index inequality constrains
   `N₁`. The proof of Theorem 5.1 has no analogue.
2. **Rigidity does not replace negativity.** For a smooth curve `Y` in the smooth locus,
   `χ(N_Y) = −K_X·Y + (n − 3)(1 − g)`. On the cube fourfold this is `−3 deg Y + 1 − g < 0`, so every
   curve is expected to be rigid. But a rigid curve can be defined over a large field, as the 27 lines
   of a cubic surface are.
3. **Counter-evidence on the cube fourfold.** The owner's earlier cube attack (summary in
   `prior/cubes/REPORT.md`; its exact models are not re-derived here) found isolated curves of genus
   ≤ 1:
   - a rational quartic over `Q(√3)`;
   - three-branch genus-one curves whose rational base curves have minimal fields `Q(√3)`, `Q(√5)`,
     `Q(√21)`, `Q(∛2)`, `Q(∛3)` and two sextic fields.

   Any subfield of a Kummer extension `Q(ζ_3)(Γ^{1/3})` has a Galois group over `Q` of the form
   (elementary abelian 3-group) ⋊ `Z/2`, so its only quadratic subfield is `Q(√−3)`. Hence no field of
   the Kummer shape suggested by Theorem F contains all these curves.

   *Status: the field-theoretic argument is a written proof; the input fields are unrefereed results of
   the earlier attack.*
4. **What survives: plane by plane.** Let `P ⊂ P^n` be a plane over `k_P`.
   - `π^{−1}(P)` is a union of Kummer surfaces `X_{A|P, d}` for the restricted arrangement, with equal
     or proportional restrictions merged. Its components are defined over `k_P(ζ_d)` adjoined the
     `d`-th roots of the proportionality constants.
   - A curve whose base image spans `P`, and which is negative on the resolved surface, is defined
     over `k_P · K_{A|P}` (Theorem 5.1).
   - Lines and conics are planar, so for them the fourfold problem is a union of surface problems.
     But the plane moves, and `K_{A|P}` with it.
5. **Families** are governed by Proposition 3.4 instead. A family of genus ≤ 1 curves sweeps a surface
   `Σ` on which its members have self-intersection 0. Nothing bounds their fields. What constrains
   their arithmetic is the Kummer cover `S'` of the parameter space.

In short: for isolated curves on surfaces, negativity confines fields of definition to the field of
`NS`. For curves on higher-dimensional covers, only the plane-by-plane statement and the family
statement survive.

## 6. Use of the framework (recipe)

1. List the dense flats and the relations of `A`. Compute `ω_X` and the singular locus (Lemma 1.1).
2. For a candidate base curve, compute the vanishing orders of the cell forms on its normalisation.
   - Prune with Corollary 2.2: at most 4 branch points for `d = 2` and at most 3 for `d = 3`.
   - Then compute `W`, the genus and the number of components (Theorem 2.1).
3. Over `Q`, compute `κ` (Remark 3.3).
   - Isolated curve: `κ` is one class.
   - Family: compute the Kummer cover `S'` of Proposition 3.4 and apply step 2 to it.
4. For surfaces, bound the fields of negative curves by `NS` (Theorem 5.1, Proposition 5.2), using the
   pieces of Proposition 4.2 and the `h^{2,0}` of Proposition 4.4 to know which pieces are algebraic.

## References

- C. De Concini, C. Procesi, *Wonderful models of subspace arrangements*, Selecta Math. (N.S.) 1 (1995)
  459–494.
- H. Esnault, V. Schechtman, E. Viehweg, *Cohomology of local systems on the complement of
  hyperplanes*, Invent. Math. 109 (1992) 557–561.
- V. Schechtman, H. Terao, A. Varchenko, *Local systems over complements of hyperplanes and the
  Kac–Kazhdan conditions for singular vectors*, J. Pure Appl. Algebra 100 (1995) 93–102.
- D. Cohen, A. Dimca, P. Orlik, *Nonresonance conditions for arrangements*, Ann. Inst. Fourier 53
  (2003) 1883–1896.
- R. Pardini, *Abelian covers of algebraic varieties*, J. reine angew. Math. 417 (1991) 191–213.
- H. Esnault, E. Viehweg, *Lectures on vanishing theorems*, DMV Seminar 20, Birkhäuser 1992.
- F. Hirzebruch, *Arrangements of lines and algebraic surfaces*, in Arithmetic and Geometry II,
  Progr. Math. 36 (1983) 113–140.
- J. Kollár, *Singularities of the minimal model program*, Cambridge Tracts in Math. 200 (2013),
  §3.1 (cones).
