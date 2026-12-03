# What ω₄ says about curves of genus one on the nine-square surface: a lemma and a finite filter

Track `carlson`. Notation as in `carlson/REPORT.md`: W = Ṽ the resolved nine-square surface, ω₄ = (π∘ρ)*η₄
Carlson's regular symmetric 4-differential, η₄ = Ñ(x; x × dx)/(m² ∏_{c≠(0,0)} ℓ_c).

**Division of labour.** The nine-genus1 track (`nine/genus-one/REPORT.md`, §8) already gives the local normal
forms of ω₄ upstairs and their consequences branch by branch (immersion, contact types at double and triple
points, excluded directions, `m_P = b_P + 2u_P`, branching only at the 20 multiple points), and it notes that
Carlson's repository (round 17, `GENUS1_BOUND.md`) proves the restriction is a non-zero constant and that this
alone bounds no degree. **New here:** (1) the order formula of Lemma 2 at every place, with a short proof
independent of the normal forms; (2) the corrected pole order along the centre line (simple, not double), so
the transversal-crossing exclusion holds on all nine lines; (3) the parity consequences (Corollary 3) and their
effect on the region left by the degree bound 152 (`reviews/genus-one-degree-bound/REPORT.md`): the pairs
(d, S1) compatible with a genus-one plane image drop from 2147 to 524 (largest d = 146; for rational plane
images every degree from 6 to 152 survives, so 152 stays the degree bound). Everything below is a **written proof,
unrefereed** unless marked.

## 1. The pole of η₄ along the centre line is simple

**Lemma 1.** Ñ(x; x × dx) is divisible by m. Equivalently, modulo x·w,
Ñ(x; w) ≡ m · Ñ′(x; w) with Ñ′ = ⅓ x·(∇A(w) × ∇B(w)), A = c₁(c₁² − c₀²), B = c₂(c₂² − c₀²),
so η₄ = Ñ′(x; x × dx)/∏_c ℓ_c has a simple pole along each of the nine cell lines.

*Proof.* Exact computation (checked independently of the second referee, who found it): on the incidence
x·c = 0, Ñ(x; c) − (m/3)·x·(∇A(c) × ∇B(c)) vanishes identically after eliminating c₀; see
`surfaces/differentials/validate.py`, which asserts the congruence modulo x·w. In the chart S = 1 the
coefficients of Ñ in dE^k dγ^(4−k) are E²(1−E²), 0, 3E²(E²+γ²−1), −2Eγ(3E²+γ²−1), 3E²γ²: all divisible by E, and
after cancelling one E the coefficient of dE³dγ is −2γ(3E² + γ² − 1), non-zero at E = 0. ∎

(Carlson's paper states "order ≤ 2 along E = 0", which is true; the order is exactly 1. Nothing in his proof
changes. Note also that A and B generate the pencil K_λ = A − λB of his §5: the web is the Jacobian condition
`x·(∇A(w) × ∇B(w)) = 0`, i.e. the line w through x touches a member of the pencil there, which is his
first-integral description in one formula.)

## 2. The lemma

Let C ⊂ W be an irreducible curve of geometric genus 1, not an exceptional curve, with plane image Γ = π(ρ(C)),
and let ψ : C̃ → Γ̃ be the induced map of normalisations, a Galois (Z/2)^r-cover (Carlson's Lemma 6.1) with
ramification index e_P ∈ {1, 2} at P ∈ C̃. A place y of Γ̃ is a *branch place* if the parity vector
v_y = (ord_y ℓ_c mod 2)_c is non-zero.

**Lemma 2.** If Γ is not a cell line, then
(a) ν*ω₄ is a nowhere vanishing section of S⁴Ω_{C̃} ≅ O_{C̃};
(b) for every place y of Γ̃: ord_y(η₄|_{Γ̃}) = −2 if y is a branch place and 0 otherwise.

If Γ is a cell line, then Γ is the centre line m = 0 and C is one of the 16 curves of Auel–Singer's
Proposition 3.3, on which ω₄ is the non-zero constant (dγ/y)⁴ (Carlson, Remark 4.3).

*Proof.* Over the cell lines the components have genus 17, 5 or 1 (Carlson's Table 1), so the last sentence is
Table 1 plus Remark 4.3. Let Γ not be a cell line.
(a) ν*ω₄ is a regular section of S⁴Ω_{C̃} = K_{C̃}⁴ ≅ O, so it is a constant; it is non-zero because Γ is not
an integral curve of the web: the integral curves are the 15 lines, Γ± and the duals Γ_λ of smooth cubics
(Carlson's Proposition 5.5), and none of them carries a curve of genus 1 that is not over a cell line — the
non-cell lines and Γ± lift to genus 0, 49, 5, and every component over Γ_λ has genus ≥ 2 (`carlson/REPORT.md`
§10.1(1): each base point c of the pencil gives at least three transversal crossings of Γ_λ with L_c, so the
cover is branched).
(b) ν*ω₄ = ψ*(η₄|_{Γ̃}). If t is a local parameter at y and s at P with t = s^e·(unit), then dt = e s^(e−1)·
(unit) ds, so a 4-differential h(t) dt⁴ with ord h = k pulls back to order e·k + 4(e − 1). By (a) this is 0
at every P; e = 2 exactly when y is a branch place (the inertia at P is non-trivial iff v_y ≠ 0, Lemma 6.1). ∎

## 3. The filter

**Corollary 3.** Let C be as in Lemma 2 with Γ not a cell line, d = deg Γ, g̃ = genus of Γ̃ (so g̃ = 1 and there
are no branch places, or g̃ = 0 and there are exactly four: Riemann–Hurwitz for ψ with g(C) = 1). Then:

1. *Off the cell lines* every branch of Γ is smooth and transversal to the four web directions (there η₄ is
   regular, and a singular branch or a web tangency makes ord_y(η₄|_{Γ̃}) > 0).
2. *No transversal crossings.* Γ does not cross any of the nine cell lines transversally by a smooth branch at a
   point lying on no other cell line (there v_y ≠ 0 forces order −2, but the simple pole of Lemma 1 allows at
   most order −1). This concerns curves that cross a cell line; the 16 curves over m = 0 lie in it.
3. *Parity, g̃ = 1.* All orders ord_y ℓ_c are even. At a point of Γ on two or three cell lines, a branch of
   multiplicity e has ord_y ℓ_c = e for every cell line not tangent to it, and at most one of the lines through
   the point is tangent; so **every branch at the 20 multiple points has even multiplicity**, hence every
   multiplicity m_P at the eight triple points is even, S1 = Σ m_P is even, and **d is even** (Bézout with any
   cell line: d = Σ_y ord_y ℓ_c).
4. *Parity, g̃ = 0.* A branch of odd multiplicity at a multiple point has an odd order on at least one cell
   line through the point (at a double crossing one line may be tangent to it, at a triple point at least two
   lines are not), so it is a branch place; hence **at most four branches at the 20 multiple points have odd
   multiplicity**, and at most four of the eight m_P are odd. The four parity vectors sum to d·(1, …, 1)
   modulo 2 (Bézout on each cell line).

Items 1–2 are the global form of nine-genus1's §8 items 1–2 (which are finer: contact at single-line points is
even, not only ≥ 2). Items 3–4 are new here and are the finite part.

**Effect on the degree-bound region** (`carlson/genus_one_filter.py`, exact, 8 s; **computer algebra only**).
Using the three inequalities of the degree bound exactly as implemented in `nine/genus-one/scripts/survivors.py`,
with the least S2 compatible with items 3–4 in place of the unconstrained least S2:

| plane image | surviving pairs (d, S1), d ≥ 6 | largest d |
|---|---|---|
| any (survivors.py, integer S2) | 2147 | 152 |
| genus 1 (d even, all m_P even) | **524** | **146** |
| rational (at most four odd m_P) | 2125 | 152 |

So a genus-one curve **whose plane image has genus one** has even plane degree ≤ 146 and lies in a quarter of
the former (d, S1) region. This is not a new degree bound for genus-one curves: when the plane image is rational
(four branch places) the numerical filters still admit every degree from 6 to 152, and the bound for all
genus-one curves on the nine-square surface remains 152 (`reviews/differentials/REPORT.md`). Item 4's mask condition and items 1–2 are not used in
the count; they act case by case in a branch census (the census tools of `search/branch-census/` encode the same
kind of mask).

## 4. Reproduction

From the repository root: `python3 -B carlson/genus_one_filter.py` (standard library only; imports the
nine-genus1 survivors module read-only). Lemma 1: `python3 -B surfaces/differentials/validate.py`.
