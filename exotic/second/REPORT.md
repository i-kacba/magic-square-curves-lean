# Second exotic track: Galois descent on the Néron–Severi group

Track `exotic2`, 2026-12-03. The ranked ideas and the one-line kills are in [`IDEAS.md`](IDEAS.md). The
scripts are in `exotic/second/scripts/`, their outputs in `exotic/second/data/`, and the Lean proposals in
`exotic/second/lean/NSField.lean.draft`.

## Outcome

1. **Theorem F (field of definition).** Let `A` be a seven-cell configuration and `X̃_A` the minimal
   resolution of its surface. Every irreducible curve `Y ⊂ X̃_A ⊗ Q̄` with `Y² < 0` is defined over the
   field `K_A`, and so is its plane image. The field is
   - `K_A = Q(√−1, √2) = Q(ζ₈)` for `7a`;
   - `K_A = Q(√−1, √3) = Q(ζ₁₂)` for `7f` (the hourglass);
   - `K_A = Q(√−1, √2, √3) = Q(ζ₂₄)` for the other six.

   The hypothesis `Y² < 0` holds for every smooth curve of geometric genus ≤ 1. More generally it holds
   whenever `δ(Y) < 1 − g + K·Y/2`, where `δ(Y)` is the total δ-invariant of `Y`; see §2.3 for how to
   compute it from the plane curve. The theorem is valid in every degree.
   - Status: written proof, unrefereed.
   - Inputs: the eigenspace decomposition (Theorem E3 of
     [`surfaces/picard/REPORT.md`](../../surfaces/picard/REPORT.md), unrefereed) and the Picard numbers
     of the six-line K3 surfaces (refereed, `reviews/picard-k3/`).
   - The Galois characters of a spanning set of `NS ⊗ Q` were recomputed from scratch here
     (`ns_field.py`, computer algebra). They agree with `surfaces/picard/galois_rank.sage` on every
     configuration: ρ, the rank over Q and every character.
2. **Corollary F1: obstruction classes, all degrees.** Let `C` be a plane curve over `Q` and let the
   components of its lift to `X̃_A` have negative self-intersection. Then every obstruction constant
   `κ` of `C` (Proposition C2 of [`search/low-degree/REPORT.md`](../../search/low-degree/REPORT.md))
   lies in the group `Γ_A`:
   - `Γ_A = ⟨−1, 2⟩` on `7a`;
   - `Γ_A = ⟨−1, 3⟩` on `7f`;
   - `Γ_A = ⟨−1, 2, 3⟩` otherwise.

   For negative curves this proves, in every degree, the pattern that `search/low-degree` recorded as an
   unproved observation, and it sharpens it per configuration. A refinement (F2) assigns each piece of
   the class of `Y` its own admissible characters. Status: written proof, unrefereed.
3. **Test on independent data** (`census_check` in §2.4; `negativity.py`).
   - All 91 census lifts (lines and smooth conics over `Q`, seven cells) of `search/low-degree` obey the
     sharpened groups: on `7a` no class 3 or 6 ever occurs, and on `7f` no class 2 or 6.
   - Every census conic over a quadratic field has its field inside `K_A`.
   - 90 of the 91 lifts are negative by an exact local computation of `δ(Y)`. That computation is
     cross-checked by a second, independent formula on every record. The exception is a genus-one lift
     of a conic on `7h` with `Y² = 0`: it is consistent with the theorem but not covered by it.
   - The geometry track's own self-intersections give `C² < 0` for all 104 line lifts of genus ≤ 1,
     cell lines included.
   - Status: computer algebra.
4. **Why −1, 2 and 3 (Proposition W).** `NS(X̃_A) ⊗ Q` is spanned by:
   - the hyperplane class;
   - the node curves;
   - lifts of lines through two crossing points of the arrangement;
   - one conic (on the `6p` pieces).

   For each of these, the Galois character is a product of 3×3 grid determinants `det(v_a, v_b, v_c)`,
   `v = (1, i, j)`, which lie in `{0, ±1, ±2, ±3, ±4}` because the triangles in a 3×3 grid have area
   at most 2. The one conic contributes the class 3 directly. Status: elementary proof plus computer
   algebra (`ns_field.py`, `lean_drafts.py`).
5. **Corollary F3: eight and nine squares.** Let `B` be a set of 8 or 9 cells and `Y ⊂ X̃_B` a curve of
   geometric genus ≤ 1. If every projection of `Y` to a seven-cell surface `X̃_A` (`A ⊂ B`) has
   negative self-intersection, then `Y` and its plane image are defined over `Q(ζ₂₄)`. This applies to
   the genus-one problem on the nine-square surface, which is finite: plane degree ≤ 152 by the
   refereed bound. The 16 known curves of Auel–Singer are over `Q(i)`, as they must be. Status: written
   proof, unrefereed.
6. **Corollary F4: what a finite-field census can see.** A negative rational curve over its field
   `F ⊆ K_A` is visible to the census of `search/ff-census` at a prime `p` exactly when `p` splits
   completely in `F` (combine Theorem F with Theorem R there).
   - The census primes 5, 7, 11, 13 are blind exactly to curves whose field is one of `Q(ζ₂₄)`,
     `Q(ζ₈)`, `Q(√2, √3)`, `Q(√−2, √−3)` (on `7b`–`7e`, `7g`, `7h`), or `Q(ζ₈)` (on `7a`).
   - They are blind to nothing on `7f`, because 13 ≡ 1 mod 12.
   - Adding the primes 17, 19, 23 and one prime `p ≡ 1 mod 24` (73, 97, …) makes the census complete
     for negative curves with a good chart.
   - Status: written proof, unrefereed.
7. **By-product (Miyaoka).** On `X̃_A`, every negative curve of geometric genus ≤ 1 has `K·Y ≤ 447`, by
   Theorem 1.3 (i) of Miyaoka (2008) with `α = 1`. So any curve of genus ≤ 1 that Theorem F does not
   cover has `Y² ≥ 0`, and either `K·Y ≥ 448` or `δ(Y) ≥ 1 − g + K·Y/2`. Status: written proof,
   unrefereed, from a refereed theorem.
8. **Lemma Θ (from the theta-function idea).** Let `C` have a normalisation of genus one and lifts that
   are unramified covers of it (`B = 0`), or let `C` be rational with `r = 0`. Suppose `C` avoids the
   triple point of a complete grid line `{a, b, c} ⊆ A`. If two of the three square roots `s_a, s_b, s_c`
   are sections of the same line bundle, then `deg C·deg(C̃ → C) ≡ 0 mod 4`; for `r = 0` they always are.
   This prunes the search for genus-one sextics with `B = 0` (`d = 6`). Status: written proof,
   unrefereed.

No new magic square was found and none was searched for. The idea that directly targets new examples
(idea 3: excluding non-degenerate `Q`-curves through the Galois-invariant lattice) needs the class
enumeration that `surfaces/picard` is doing next. §3 gives the identity it needs.

## 1. Setting

As in [`surfaces/invariants/NAMES.md`](../../surfaces/invariants/NAMES.md):
- cells `c = (i, j)` carry `l_c = m + iS + jD`;
- `X_A = {x_c² = l_c : c ∈ A} ⊂ P⁶` for `|A| = 7`, a complete intersection of four quadrics with
  `K_{X_A} = O(1)`;
- `σ: X̃_A → X_A` is the minimal resolution of the `8t` nodes (`t` = number of kept triple points), and
  `H = σ*O(1) = K_{X̃_A}`;
- `G = (Z/2)^A/±1` is the covering group, `π: X_A → P²` the quotient map, and `π*O_{P²}(1) = 2H`.

For a plane curve `C` and a component `Y` of its lift, `r` is the rank of the stabiliser `H_Y ⊂ G`,
`deg(Y → C) = 2^r` and `K·Y = H·Y = 2^{r−1} d` with `d = deg C`. For an even subset `T ⊆ A`, `e_T` is
the `χ_T`-isotypic projector on `NS(X̃_A) ⊗ Q` and `NS_T` its image. Theorem E3 of `surfaces/picard`
identifies the pieces:
- `NS_∅ = H²(Ŷ)` (plane blown up at the triple points);
- for `|T| = 2, 4`, `NS_T` is spanned by node classes and, when `|T| = 4` has no collinear triple, one
  del Pezzo class;
- for `|T| = 6`, `NS_T ≅ NS(K̃3_T)⁻`, as Hodge structures and as Galois modules.

## 2. Theorem F

### 2.1 The Galois module `NS(X̃_A)`

The Galois group `Gal(Q̄/Q)` commutes with `G` (the sign changes are defined over `Q`), so it preserves
every piece `NS_T`. A spanning set of `NS ⊗ Q` with explicit Galois characters:

| piece | spanning classes | defined over | character |
|---|---|---|---|
| `T = ∅` | `H`, and `Σ_{N over p} N` for each kept triple point `p` | `Q` | trivial |
| node part of `T` (`T ∩ T_p = ∅`) | `ν_{p,T} = Σ_N χ_T(N) N`, `N` the 8 node curves over `p` | node curves over `Q(√(l_d(p)/l_{d'}(p)))` | `Q(√Π_{d∈T} l_d(p))` |
| del Pezzo part (`|T| = 4`, no collinear triple) | `L⁺ − L⁻`, `L` the line through `l_a ∩ l_b` and `l_c ∩ l_d` | halves over `Q(√c_T)` | `c_T = l_a(Q) l_b(Q) l_c(P) l_d(P)`, `P = l_a ∩ l_b`, `Q = l_c ∩ l_d` |
| K3 part (`|T| = 6`) | `C⁺ − C⁻` for the basis split curves of `surfaces/picard/split_lattice.json` | halves over `Q(√c)` | `c` from `f_T ∘ φ = c·g²` |

Checks made by `ns_field.py` (exact; about 7 s of CPU time):
1. **Node characters.** The node over `p` with sign vector `ε` has coordinates
   `x_d = ε_d √(l_d(p))`. Galois changes `ε` by the signs of `σ(√l_d(p))/√l_d(p)`, so it multiplies
   `ν_{p,T}` by `Π_{d∈T} σ(√l_d(p))/√l_d(p)`. The values `l_d(p)` at triple points are `±1, ±2`.
2. **Del Pezzo characters.**
   - All 78 four-sets without a collinear triple were checked, each with all three pairings, and the
     pairings agree.
   - Character sums confirm the result: `Σ_{P∈P²(F_p)} (Π_{c∈T} l_c(P) / p) = (c_T/p)·p` for every
     prime `5 ≤ p < 60`. This shows the anti-invariant part has rank 1 with character `c_T`.
   - Distribution of `c_T`: 50 trivial, 12 of class 3, 8 of class 6, 4 of class −2, 4 of class −3.
3. **K3 characters.**
   - The square class of every basis curve of every one of the sixteen types was re-derived: the curve
     is parametrised, `f_T` is pulled back and factored exactly.
   - All agree with `surfaces/picard`.
   - The basis size equals `ρ(K3_T) − 16 − n₃(T)` with the refereed Picard numbers, so the basis spans
     `NS(K̃3_T)⁻ ⊗ Q`.
4. **Rank.** `1 + t + #(node classes) + #(dP classes) + #(K3 classes) = ρ(X̃_A)` = 60, 57, 61, 56, 56,
   58, 54, 54 for `7a`…`7h`, which is Corollary P1 of `surfaces/picard`.
5. **Result.** Every character lies in `⟨−1, 2⟩` for `7a`, in `⟨−1, 3⟩` for `7f`, and in `⟨−1, 2, 3⟩`
   (all eight classes occur) for the others. The Galois-invariant ranks are 33, 32, 32, 32, 30, 36, 31
   and 30.

Output: `data/ns_field.json`.

### 2.2 Statement and proof

**Theorem F.** Let `K_A` be the field generated by the square roots of the characters of §2.1.
- (a) `Gal(Q̄/K_A)` acts trivially on `NS(X̃_A ⊗ Q̄)`.
- (b) Every irreducible curve `Y ⊂ X̃_A ⊗ Q̄` with `Y² < 0` is defined over `K_A`. So is `π(σ(Y))`,
  if `Y` is not a node curve.
- (c) Let `C` be a plane curve over a field `F ⊆ Q̄` whose lift components satisfy `Y² < 0`. Then the
  components are defined over `F·K_A`. For `F = Q`, every obstruction constant `κ_n`, `n ∈ N(C)`, lies
  in `Γ_A`, the subgroup of `Q*/Q*²` generated by the characters.

*Proof.*
- (a) The classes of §2.1 span `NS ⊗ Q` (§2.1, item 4), and each is a combination of classes of curves
  defined over `K_A`, so `Gal(Q̄/K_A)` fixes `NS ⊗ Q` pointwise. Since `X̃_A` is simply connected
  (Theorem E3, proof of Proposition E2 in `surfaces/picard`), `NS` is torsion-free and embeds in
  `NS ⊗ Q`; so the action on `NS` is trivial.
- (b) Let `σ ∈ Gal(Q̄/K_A)`. Then `σ(Y)` is an irreducible curve with class `σ_*[Y] = [Y]`. If
  `σ(Y) ≠ Y`, then `Y·σ(Y) ≥ 0`, because distinct irreducible curves meet non-negatively. But
  `Y·σ(Y) = [Y]² < 0`, a contradiction. So `Y` is stable under `Gal(Q̄/K_A)`, and a stable closed
  subscheme of a variety over `K_A` descends to `K_A`. The maps `σ` and `π` are defined over `Q`.
- (c) The components of the lift are `G`-translates of one another, so they have the same
  self-intersection. By (b) each is defined over `K_A`, hence over `F·K_A`. For `F = Q`, Proposition C2
  of `search/low-degree` says the field of definition of a component is exactly `Q(√κ_n : n ∈ N(C))`.
  This field lies in `K_A`, so each `κ_n ∈ Γ_A`. ∎

*Status: written proof, unrefereed.* The one deep input is the spanning statement (a). It rests on
Theorem E3 (unrefereed) and on the refereed K3 Picard numbers. The intersection-theory core is
formalised abstractly as `fixed_of_negative` in the Lean draft.

**Refinement F2 (piece by piece).** Let `C` be over `Q`, `Y` a negative component, and
`T ∈ N(C)` with `e_T[Y] ≠ 0`. Then `κ_T(C)` is one of the characters occurring in `NS_T`.

*Proof.* For `σ ∈ Gal(Q̄/Q)`, `σ(Y) = g_σ Y` for some `g_σ ∈ G`, since the components form one
`G`-orbit and `C` is Galois-stable. So `σ(e_T[Y]) = e_T[g_σ Y] = χ_T(g_σ) e_T[Y]`. By Kummer theory
(Proposition C2), `χ_T(g_σ) = σ(√κ_T)/√κ_T`. Hence `e_T[Y]` is a Galois eigenvector with character
`κ_T`. ∎

For example, a piece of type `6b`, `6e` or `6g` has `NS_T = 0`, so the class of a negative component has
no component there at all. A piece of type `6a` or `6j` admits only the class −2.

### 2.3 When is `Y² < 0`?

By adjunction on `X̃_A`, `Y² = 2p_a(Y) − 2 − K·Y = 2g − 2 + 2δ(Y) − 2^{r−1}d`. A second expression
uses the covering group: `Σ_{g∈G/H_Y} gY = 2dH − 2 Σ_p μ_p Σ_{N/p} N`, where `μ_p` is the multiplicity
of `C` at the kept triple point `p`. This needs `π*e_p = 2 Σ_{N/p} N` (Lemma E1 of `surfaces/picard`).
It follows that

  `Y² = 2^r (d² − Σ_p μ_p²) − Σ_{g ∉ H_Y} Y·gY`.

In particular `Y² < 0` whenever `Σ_p μ_p² > d²`; this covers every line through two kept triple points.

For a smooth plane curve `C`, both `δ(Y)` and `Σ_{g∉H} Y·gY` are sums of local terms over the points
where cells of `A` vanish on `C`:

| local situation on `C` | branches of `Y` there | paired by | intersection of a pair |
|---|---|---|---|
| one cell vanishes to even order `2k` (tangency) | `2^r` | `e_c` | `k` |
| one cell vanishes to odd order `2k + 1 ≥ 3` | `2^{r−1}`, each with `δ = k` | — | — |
| crossing point of `a, b ∈ A`, orders `1, v` | `2^{r−1}` | `e_b` | `v` |
| kept triple point, orders `1, 1, 1` | separated on the node curve | — | — |
| kept triple point, orders `1, 1, v ≥ 2` (tangent to `c`) | `2^{r−1}` | `e_c` | `v − 1` |

A pair lies on `Y` (and contributes to `δ(Y)`) when its pairing element is in `H_Y`. Otherwise it
contributes to `Y·eY`. Here `H_Y` is generated by the inertia elements `e_mask`, since `P¹` has no
unramified covers.

*Derivation of the triple-point rows.* At a node, `X_A` is the cone `x_c² = αx_a² + βx_b²`. Its
resolution has the node curve as the space of tangent directions.
- A branch `s ↦ (s, ±γs, ±√α' s^v)` has direction `(1 : ±γ : 0)` when `v ≥ 2`. The two branches that
  differ in the sign of `x_c` reach the same point.
- In the chart coordinates `(x_a, z = x_c/x_a)` they are `z = ±√α' s^{v−1}`, so they meet with
  multiplicity `v − 1`.
- For `v = 1` the four directions are distinct.

**Check on the census** (`negativity.py`, exact, 3 s; output `data/negativity.json`).
- For all 91 lifts (lines and smooth conics over `Q`, seven cells), the script recomputes `r` from the
  masks and agrees with the census.
- It computes `Y²` from adjunction (with the census genus) and, independently, from the orbit formula.
  The two agree on every record.
- **90 lifts have `Y² < 0`**, in fact `Y² ≤ −4`.
- One has `Y² = 0`: the genus-one lift (`r = 3`) of the conic
  `49D² + 226DS − 450Dm + 49S² − 450Sm + 657m² = 0` on `7h`. Two crossing points of cells `a, b ∈ A`
  lie on it with `e_b ∈ H_Y`, giving `δ = 4`. Its components are defined over `Q(√−1, √2) ⊂ K_{7h}`
  anyway.

An independent confirmation for lines, including cell lines, which the table above does not treat:
the geometry track's `surfaces/invariants/lines.json` (Proposition 7.1 there) lists `C²` for every
lifted component. All 104 line lifts of genus ≤ 1 on `7a`–`7h` have `C² < 0`.

*Status: computer algebra plus a written local analysis, unrefereed.*

### 2.4 Test of Corollary F1 against the census

This test uses independent data. Theorem F was formulated from the `NS` side, and the census
obstruction constants come from `search/low-degree`. Over `Q`, the `κ`'s that occur are:

| configuration | `Γ_A` (Theorem F) | classes seen in the census |
|---|---|---|
| `7a` | ⟨−1, 2⟩ | −2, −1, 1, 2 |
| `7f` | ⟨−1, 3⟩ | −3, −1, 1, 3 |
| `7b`, `7d`, `7e`, `7h` | ⟨−1, 2, 3⟩ | −3, −2, −1, 1, 2, 3, 6 |
| `7c` | ⟨−1, 2, 3⟩ | −3, −2, −1, 1, 2, 6 |
| `7g` | ⟨−1, 2, 3⟩ | −2, −1, 1, 2, 3, 6 |

The census conics over quadratic fields are over `Q(i)`, `Q(√−2)` (`7b`), `Q(√−3)` (`7c`, `7g`, `7h`),
`Q(√2)`, `Q(√6)` (`7e`), `Q(√3)` (`7f`, `7g`, `7h`) and `Q(√−2)` (`7g`); all lie in `K_A`. No violation.

### 2.5 Miyaoka's bound for negative curves

Theorem 1.3 (i) of Miyaoka (Publ. RIMS 44 (2008), quoted verbatim in
[`literature/MIYAOKA.md`](../../literature/MIYAOKA.md)) holds on any smooth surface of non-negative
Kodaira dimension. For `X̃_A`, `3c₂ − K² = 224`; with `α = 1` it reads `Y² ≥ K·Y − 6g − 442`. So a
negative curve of geometric genus `g ≤ 1` has `K·Y ≤ 447`, i.e. `d ≤ 447/2^{r−1}`. Conversely, a curve of
genus ≤ 1 with `K·Y ≥ 448` has `Y² ≥ 0`. Theorem F is therefore a statement about a bounded part of the
classification, and the bounded part contains everything found so far. *Status: written proof,
unrefereed.*

## 3. Curves over `Q` and the Galois-invariant lattice

For any curve `Y` (`μ_p` = multiplicity of `C` at the kept triple point `p`, `m_N = Y·N`):

  `e_∅[Y] = 2^{r−5} (dH − Σ_p μ_p Σ_{N/p} N)`,   `(e_∅[Y])² = 2^{2r−6} (d² − Σ_p μ_p²)`,

  `Y² = 2^{2r−6} d² − ½ Σ_N m_N² + Σ_T o_T²`  (★)

Here `o_T` is the component of `e_T[Y]` orthogonal to the node classes, so `o_T² ≤ 0`. Also
`Σ_{N/p} m_N = 2^{r−1} μ_p`.

If `Y` is defined over `Q`, two constraints apply:
- every `o_T` lies in the Galois-invariant part of the K3 or del Pezzo piece;
- `m_N` is constant on Galois orbits of node curves.

The invariant parts are small. They are:
- the del Pezzo classes with `c_T = 1`, 13 to 15 per configuration;
- in the K3 pieces, only the classes of the split coincidence lines `S = 0`, `D = 0`, `S ± D = 0`, which
  are degenerate curves.

Combined with (★) and genus ≤ 1 (`Y² ≤ −K·Y`), this is the input for a lattice argument excluding
non-degenerate `Q`-curves. That argument is class enumeration in a lattice of rank 30–36, which is the
next task of `surfaces/picard`; it is handed over (`IDEAS.md`, idea 3). *Status of (★): written proof,
unrefereed.*

## 4. Eight and nine squares (Corollary F3)

Let `B` be a set of 8 or 9 cells and `Y ⊂ X_B` an irreducible curve with plane image `C`. Let `N_B(C)`
be its relation group, of dimension `|B| − 1 − r`, with `r ≤ 3` for genus ≤ 1. For `A ⊂ B`, `|A| = 7`,
let `Y_A = pr_A(Y)`.

**Corollary F3.** If `Y_A² < 0` on `X̃_A` for every seven-subset `A ⊂ B`, then `Y` is defined over
`Q(ζ₂₄)`.

*Proof.*
1. Let `σ ∈ Gal(Q̄/Q(ζ₂₄))`. By Theorem F, `σ` fixes every `Y_A`, hence fixes `C`, so `σY = gY` for
   some `g ∈ G_B`.
2. From `pr_A(gY) = Y_A` we get `g|_A ∈ H_{Y_A}`, the annihilator of `N_A(C) = N_B(C) ∩ P(A)`. So
   `χ_T(g) = 1` for every relation `T ∈ N_B(C)` with `|T| ≤ 6`.
3. **Lemma.** If `dim N_B ≥ 3`, then `N_B` is spanned by its elements of size ≤ 6. *Proof:* otherwise
   their span `V'` is a proper subspace, and the coset `N_B ∖ V'` contains at least `|V'|` vectors, all
   of size 8. Two size-8 vectors differ by a vector of size 2 (`|B| = 9`), or coincide (`|B| = 8`). So
   `V'` would consist of 0 and size-2 vectors sharing a common cell, and such a set closed under
   addition has at most 2 elements. Then `dim N_B ≤ 2`.
4. Here `dim N_B = |B| − 1 − r ≥ 4`, so `g ∈ H_Y` and `σY = Y`. ∎

*Status: written proof, unrefereed.*
- Every curve of genus ≤ 1 on the nine-square surface with negative seven-cell projections, and its
  plane image, is defined over `Q(√−1, √2, √3)`.
- Practical consequence for the genus-one problem on the nine-square surface (`nine/genus-one/`):
  searching over `F_p` with `p ≡ 1 mod 24` loses none of these curves.
- The 16 curves of Auel–Singer lie over the centre line `m = 0`. All their seven-cell projections
  are negative: `surfaces/invariants/lines.json` gives `C² = −4` for the lift of `m = 0` on every one
  of `7a`–`7h`. The same value follows from §2.3 when `A` omits the centre: three antipodal pair masks
  and one single mask, `r = 3`, no pairing element in `H_Y`, `δ = 0`. The curves are over `Q(i)`, as
  required.
- F3 does **not** say that `NS(X̃₉)` is defined over `Q(ζ₂₄)`. Auel–Singer (arXiv:2609.09351, §4)
  exhibit divisor classes on the nine-square surface over `Q(i, √2, √3, √5)`, coming from preimages of
  lines on quartic del Pezzo projections. Their components have genus 5 or 17. A curve of genus ≤ 1
  whose projections are not all negative is not covered.

## 5. Finite-field censuses (Corollary F4)

`search/ff-census` proves (Theorem R there) that a non-degenerate rational curve over a number field
`F` with a degree-one prime above `p ≥ 5` and a good chart at `p` reduces to a member of the `F_p`
census. By Theorem F, a negative rational curve has `F ⊆ K_A ⊆ Q(ζ₂₄)`. `F/Q` is abelian, so a degree-one
prime exists iff `p` splits completely, i.e. `p mod 24 ∈ Gal(Q(ζ₂₄)/F)`. The census primes 5, 7, 11,
13 are the classes 5, 7, 11, 13 mod 24. The subgroups of `(Z/24)*` avoiding all four are `{1}`,
`{1, 17}`, `{1, 19}`, `{1, 23}`. So the census is blind exactly to the negative rational curves whose
field of definition is:

| field `F` | fixed by | missing on |
|---|---|---|
| `Q(ζ₂₄) = Q(√−1, √2, √3)` | 1 | `7b`–`7e`, `7g`, `7h` |
| `Q(ζ₈) = Q(√−1, √2)` | 17 | all except `7f` |
| `Q(√−2, √−3)` | 19 | `7b`–`7e`, `7g`, `7h` |
| `Q(√2, √3)` | 23 | `7b`–`7e`, `7g`, `7h` (the `7g` curve was found at 23) |

On `7f`, `K = Q(ζ₁₂)` and 13 ≡ 1 mod 12, so nothing negative is missed there. Recommendation: add 17,
19, 23 and one prime `≡ 1 mod 24` (73 or 97), or work over `F_{p²}` at one prime where the residue
degree of `K_A` is 2 (for example `F₂₅` covers `K_A ⊗ Q₅`). *Status: written proof (Theorem F + Theorem R
of `search/ff-census`), unrefereed.*

## 6. Lemma Θ (degree modulo 4)

**Setting.** Let `C` have normalisation `E` of genus one and `B = 0`, so `φ*l_c = 2D_c` for all
`c ∈ A`. Then `D_c ∈ |L_c|` with `L_c² ≅ M = φ*O(1)`, `deg M = d` even, and `s_c ∈ H⁰(L_c)` with
`s_c² = φ*l_c`. Let `{a, b, c} ⊆ A` be a complete grid line with midpoint `b`, so `l_a + l_c = 2l_b`,
and suppose `C` misses its triple point `P₀`.

**Lemma Θ.** If `L_a ≅ L_c` (or `L_a ≅ L_b`, or `L_b ≅ L_c`), then `d ≡ 0 mod 4`. The same holds with
`E = P¹` for rational curves with `r = 0`, where all `L_c ≅ O(d/2)`.

*Proof.*
1. With `L_a ≅ L_c` and the scalars adjusted, `(s_a + is_c)(s_a − is_c) = 2s_b²` in `H⁰(M)`.
2. A common zero of the two factors is a common zero of `s_a` and `s_c`, which maps to `P₀`. So the two
   divisors are disjoint.
3. Their sum is `2·div(s_b)`, which is even, so each divisor is even. Then `deg L_a = d/2` is even.
4. The other two cases use `(s_a ± √2 s_b)(s_a ∓ √2 s_b) = −s_c²` and its analogue. ∎

*Status: written proof, unrefereed.*

**Consequences.**
- A genus-one curve with `B = 0` and `d ≡ 2 mod 4`, for instance a sextic, gives every avoided complete
  grid line three pairwise distinct square-root classes in `Pic⁰(E)[2]`-torsor terms.
- A rational curve with `r = 0` and `d ≡ 2 mod 4` passes through every kept triple point.
- These are cheap filters for the sextic `B = 0` search of `search/low-degree`.
- The bicuspidal quartic found there has `d = 4`, consistent.

A related observation kills the naive theta construction. Seven squares obtained as translates of one
section by torsion points are related by finite-order operators `ρ`. A progression relation
`ρv + ρ⁻¹v = 2v` forces `(ρ − 1)²v = 0`, hence `ρv = v`.

## Literature searched

Web searches on 2026-12-03:
- "curves of negative self-intersection field of definition Néron-Severi group Galois action trivial";
- "magic square of squares surface Néron-Severi Galois action field of definition";
- earlier the searches listed in `exotic/REPORT.md`.

The principle that a negative curve is the unique effective divisor in its class, and so has no
Galois conjugates once Galois fixes `NS`, is standard. It is used for Galois orbits of `(−1)`-curves on
rational surfaces and for fields of definition of `NS` on elliptic and Fermat surfaces; see:
- arXiv:2012.04806 (factorisation centres, §on Galois orbits of `(−1)`-curves);
- arXiv:2007.14043 (fields of definition of elliptic fibrations);
- arXiv:2607.17387 (Galois-invariant Néron–Severi ranks of Fermat surfaces).

For the magic-square surfaces themselves:
- Auel–Singer (arXiv:2609.09351v1) note that the 256 nodes of the nine-square surface are defined
  over `Q(ζ₈)`, which is consistent with the node characters `⟨−1, 2⟩` here.
- Auel–Singer, and arXiv:2406.09364, recall Lang's prediction of finitely many curves of genus ≤ 1.

We found no application of the negative-curve principle to these surfaces. Nor did we find any
statement that their low-genus curves are defined over `Q(ζ₂₄)`. The Galois module itself is the work
of `surfaces/picard` and is recomputed here.

## Reproduce

All commands run from the repository root with the project's `.venv` (sympy). Every script is exact.

| script | what | time |
|---|---|---|
| `.venv/bin/python exotic/second/scripts/ns_field.py` | characters of all spanning classes; ranks; `K_A`; dP character sums for `5 ≤ p < 60` → `data/ns_field.json` | 7 s CPU |
| `.venv/bin/python exotic/second/scripts/negativity.py` | `δ(Y)` and `Y²` of the 91 census lifts, two formulas → `data/negativity.json` | 3 s |
| `.venv/bin/python exotic/second/scripts/census_check.py` | §2.4 table (census `κ` against `Γ_A`; quadratic-field conics) → `data/census_check.json` | 2 s |
| `.venv/bin/python exotic/second/scripts/j_invariants.py` | `j`-invariants of the census genus-one lifts (kills idea 5) → `data/j_invariants.json` | 10 s |
| `.venv/bin/python exotic/second/scripts/lean_drafts.py` | writes `lean/NSField.lean.draft` (78 identities checked first) | 5 s |

Inputs read:
- `surfaces/picard/split_lattice.json` and `split_curves.json` (basis curves);
- `surfaces/invariants/configurations.json`;
- `search/low-degree/census.json`.

## Statements for Lean

Proposed in `exotic/second/lean/NSField.lean.draft` (not compiled by this track):
1. `crossing_values`: `det(v_a, v_b, v_c) ∈ [−4, 4]` for all cells. It is finite and needs `decide`;
   the Lean track may prefer `fin_cases`. This is the arithmetic reason for `⟨−1, 2, 3⟩` (Proposition W).
2. `dp_a_b_c_d` (78 identities, `ring`): on the line through `l_a ∩ l_b` and `l_c ∩ l_d`, the product of
   the four cell forms is `c_T` times a square. These are the del Pezzo characters of §2.1.
3. `fixed_of_negative`: the abstract core of Theorem F. If a map on curves preserves classes, distinct
   curves meet non-negatively, and `Y·Y < 0`, then the map fixes `Y`. It uses `omega` and has no deep
   input.
4. Ready to state with named hypotheses: Theorem F(b) with "`Gal(Q̄/K_A)` acts trivially on `NS`" as a
   hypothesis, and the size-≤6 spanning lemma of §4 (finite linear algebra over `ZMod 2`).

## Next (by expected value)

1. **Exclude non-degenerate `Q`-curves through `NS^{Gal_Q}`** (rank 30–36, all generators explicit).
   This means enumerating the classes `v` with `v·H = e`, `−2 − e ≤ v² ≤ −e`, non-negative on the node
   curves and on the lifts of the degenerate lines, using (★) and Refinement F2. A negative result in a
   range of `e` excludes every non-degenerate curve of genus ≤ 1 over `Q` in that range, in all plane
   degrees at once. This belongs with the class enumeration of `surfaces/picard`. It needs the integral
   overlattice `NS ⊃ ⊕ L_T` (unknown index, a power of 2 and 3).
2. **Census at the missing primes:** 17, 19, 23 and 73 (or `F₂₅`) at root degree ≤ 4. By §5 this closes
   the only blind spots of `search/ff-census` for negative rational curves.
3. **Nine-square genus one over `Q(ζ₂₄)`:** run the finite-field side of `nine/genus-one/` at
   `p ≡ 1 mod 24`, which loses no curve with negative projections (§4).
4. **Curves with `Y² ≥ 0`** are the only genus-≤1 curves outside Theorem F. Two directions:
   - Characterise them: they need `δ(Y) ≥ 1 − g + K·Y/2`, as for the `7h` conic.
   - For `σ ∈ Gal(Q̄/K_A)`, `σY` is linearly equivalent to `Y`, so `Y·σY = Y² ≥ 0`. When `C` is over `Q`
     this forbids `g_σ` from being a pairing element at any point where `Y` meets `g_σY`. Make this a
     second theorem.
5. **Algebraic Brauer group.** Compute `Br₁(X̃_A)/Br₀ = H¹(Gal(K_A/Q), NS)` once the integral `NS` is
   known. It cannot obstruct, because degenerate rational points exist, but it would complete the
   arithmetic picture.
