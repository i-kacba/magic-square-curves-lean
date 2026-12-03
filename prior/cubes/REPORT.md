# Prior work: low-genus curves on the semi-magic cube fourfold

**Credit.** Results of the owner's earlier attack on 3×3 semi-magic squares of nine distinct cubes and of
its review (paused December 2026). The low-genus material summarised here was previously unpublished.
The work was done by AI agents under the direction of [@i-kacba](https://github.com/i-kacba). Other parts of
that attack are public at [github.com/i-kacba/semi-magic-cubes](https://github.com/i-kacba/semi-magic-cubes);
the curves below are not in that repository. This is a one-page summary for the later "general method"
stage of this project. It is not an import of the full report.

Labels: **unrefereed** (written proof, unrefereed), **computed** (exact finite-field or rational
computation, not replayed here), **open**.

## Setting

The nine cells of a semi-magic square of cubes satisfy four "rectangle" equations: additive value forms
`M_ij = P_i + Q_j` with each `M_ij` a cube. The cubes of the nine roots therefore lie on a fourfold
`X ⊂ P⁸` cut out by four diagonal cubics. A curve on `X` has a *root degree*. Cubing gives its *value image*.
`D` is the discriminant of the axial shapes (a section of `L¹²`). The analogy with our setting replaces
squares by cubes and the (ℤ/2)-cover of the plane of magic squares by a (ℤ/3)-cover of the space of value
grids.

## Curves found

| Curve | Statement | Label |
|---|---|---|
| Elliptic, root degree 9, over ℚ̄ | Take the Fermat cubic `T³ + U³ + H³ = 0` with value forms `M_ij = ω^i H + (T, ωT, U)_j`. **The nine cell forms are six flex tangents**, so each cell ratio has divisor `3(F − F₀)` with `F, F₀` flexes. By Kummer theory the root normalisation is the multiplication-by-3 cover (degree 9, étale). `D` has 108 simple zeros. The image has no real points. | unrefereed |
| Fixed axial shape | If the ratio of two gaps in one axis is constant, every curve of genus 0 or 1 through the positive chamber is excluded. Over ℚ̄ exactly two value-image types occur (a line on `D = 0`, and the plane cubic above), both with root genus 1. | unrefereed |
| Genus 0, quartic, over ℚ | A smooth rational quartic in root space, defined over ℚ (coefficients written in ℚ(√−15)), with birational cubing and nine generically distinct non-zero values off `D = 0`. **Its real locus is empty.** It is the unique lift of one residue orbit at 2. A second quartic arises over ℚ(√3) from a census at 11. Both are quadratic embeddings of one conic and both miss the positive chamber. A specialisation gives a semi-magic square of nine distinct non-zero cubes over ℤ[i]. | unrefereed (construction checked by exact computation) |
| Elliptic with real points | Over ℚ(∛3), with normalisation `u³ − v³ = w³`. It misses the positive chamber. | unrefereed |
| Repeated cells | Klein's rank-one family on `y³ − x³ = 7` gives infinitely many positive grids with repeated cells. | unrefereed; rank by PARI |

## Methods (the transferable part)

1. **Divisors of cell ratios and Kummer theory.** A product of cell ratios is a k-th power iff a divisor
   class vanishes in `Pic⁰`. Curves on which many cell lines meet with high contact (flex tangents for
   cubes) carry étale covers of low genus. The square analogue is curves on which many cell lines are
   tangent. Compare the census of conics tangent to cell lines in [../squares/REPORT.md](../squares/REPORT.md) A4.
2. **Fixed-shape reduction to maps into a fixed elliptic curve.** Each column gives a map to a fixed
   Fermat cubic `F`. Comparing inverse images of a fixed divisor forces all column maps to differ by
   `Aut(F, W)`. This rules out fixed-shape families in every degree. The square analogue is the coset
   classifications on `S ⊂ E³` and `T ⊂ E⁶` (B3–B5 there).
3. **Ramification bookkeeping.** A table of possible numerical types (root genus, value genus, cover
   degree, branch count). A sixth-root cover of `D`, whose character eigenspace has dimension
   `g − 1 + Σ(1 − q_p/6)`, gives "two independent differentials of one character ⇒ genus ≥ 2".
   For genus 1 and positive rank the joint cover must ramify (Hermite–Minkowski).
4. **Real-locus and chamber obstructions** (negative-definite conic conditions, Rolle at positive points)
   and Fermat's theorem for exponent 3 at rational deck endpoints.
5. **Finite-field censuses with lifting.** Enumerate every binary parametrisation of degree `d` over `F_p`
   (`p = 5, 7, 11`) satisfying the rectangle equations with nine non-zero, pairwise non-proportional
   forms, up to symmetry. Then lift to `ℤ_p`. An empty census at `p` excludes every rational curve of
   that degree with a good chart at `p`. This was done for rational curves of root degree 4–8, and for
   genus-1 curves over rational value curves up to value degree 16 at 5, 13 at 7 and 11 at 11.
   **This is the most directly reusable machinery for classifying low-degree rational curves on the
   seven- and eight-square surfaces by reduction.** Label: computed.

## Left open there

Rational curves of root degree 4 with birational cubing in general (only local results at 2 and 3); higher
degrees beyond the censuses; genus-1 curves over elliptic value curves of large degree.
