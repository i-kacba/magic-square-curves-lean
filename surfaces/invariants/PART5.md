# Invariants, part 5 (wind-down): curves through P₀ in the catalogue, the Y² = 0 fibres, state for resumption

Follow-up to `PART4.md`. This round was cut short by the wind-down; it completes existing work only.
Notation as in `PART4.md`: k = K·Y, P₀ = (1 : 0 : 0), G = sign group, H_Y the stabiliser of a lift
component Y (spanned by the inertia masks for rational plane normalisation).

## Outcome

1. **The lifts of the eight coincidence lines through P₀ are catalogued** (`origin_lines.py`,
   `origin_lines.json`). For each line, on each surface, the file gives (genus, K·Y, Y², δ, node
   incidence) and the stabiliser H_Y, which says exactly which of the 64 points over P₀ each component
   contains. The 23 lifts of genus ≤ 1 are entries of `curve_catalogue.json`.
   *(computer algebra, exact; local analysis as in `PART4.md` §3)*
2. **All four known genus-one curves with Y² = 0 are full fibres of quadric (genus-5) fibrations.**
   These are the `7h` curve and the three on `7g`.
   - Each has four tangent cells with no collinear triple.
   - The rank-4 quadric Σλ_c x_c² = 0 they define contains X_A. The lift maps into a ruling line, and
     K·F = 8 = K·Y forces Y to be a full fibre.
   - In every case Πλ is a square, so both rulings are defined over Q.
   - (`fibres_7g.py`, `fibres_7g.json`; *written proof, unrefereed, + exact check*; the `7h` case
     reproduces `exotic/second/PART2.md` §1.3.)
3. **`PART4.md` corrected** with the referee's interim points (`region.py` recomputed):
   - on eight cells K = 2H, so K·Y is even and the negative-curve bounds are 954 / 958;
   - Hodge index on Y − hY gives Y·hY ≥ Y². For Y with trivial stabiliser in a free H ≅ (Z/2)³:
     - T_H ≥ 7C²/8, where T_H counts intersection multiplicities;
     - a curve disjoint from its seven translates has k ≤ 37 (g = 0) or k ≤ 42 (g = 1). This replaces
       289/336.
4. **The census quartic with two cusps (`7g`) is in the catalogue with plane data only.**
   - Its cusps sit at the two kept triple points (1:0:±1) with μ = 2, so K·Y = 8, n = 16 and the orbit
     divisor has D² = 512.
   - Hence 2δ + I = 40, with I the total intersection of a component with the others.
   - δ and Y² are not computed.
5. **Not done:** the `7d` quintic (its equation is stored in a Kummer chart; see below), the K·D ≤ 16
   lattice enumeration, and the non-bigness proof for the hourglass. All three are described under
   "State for resumption".

## 1. The 64 points over P₀ and the lines through them

- The 64 points are the sign vectors (x_c = ±1)_{c∈A} modulo ±1. G permutes them simply transitively.
- π is étale over P₀, and P₀ lies on no cell line.
- For a line L through P₀, each of the 64 points lies on exactly one component of the lift of L. The
  component through x contains exactly x·H_Y, i.e. 2^r points.
- Two components through the same point x, over different lines L and L′, meet only over P₀ (the lines
  meet only there). They meet transversally in |H_L ∩ H_L′| points (`intersections_through_x0` in the
  JSON).

Lifts (genus / K·Y / Y² / points of the 64 per component); δ = 0 throughout:

| config | S = 0 | D = 0 | S = D | S = −D | S = 2D | S = −2D | D = 2S | D = −2S |
|---|---|---|---|---|---|---|---|---|
| 7a | 0/2/−4/4 | 0/2/−4/4 | 5/8/0/16 | 5/8/0/16 | 5/8/0/16 | 5/8/0/16 | 49/32/64/64 | 49/32/64/64 |
| 7b | 0/2/−4/4 | 0/2/−4/4 | 1/4/−4/8 | 5/8/0/16 | 5/8/0/16 | 17/16/16/32 | 17/16/16/32 | 49/32/64/64 |
| 7c | 0/2/−4/4 | 0/2/−4/4 | 1/4/−4/8 | 5/8/0/16 | 17/16/16/32 | 17/16/16/32 | 17/16/16/32 | 17/16/16/32 |
| 7d | 0/2/−4/4 | 0/2/−4/4 | 1/4/−4/8 | 1/4/−4/8 | 17/16/16/32 | 17/16/16/32 | 17/16/16/32 | 17/16/16/32 |
| 7e | 0/2/−4/4 | 0/2/−4/4 | 1/4/−4/8 | 5/8/0/16 | 17/16/16/32 | 17/16/16/32 | 5/8/0/16 | 17/16/16/32 |
| 7f | 0/2/−4/4 | 0/2/−4/4 | 0/2/−4/4 | 5/8/0/16 | 5/8/0/16 | 49/32/64/64 | 5/8/0/16 | 49/32/64/64 |
| 7g | 0/2/−4/4 | 0/2/−4/4 | 5/8/0/16 | 5/8/0/16 | 5/8/0/16 | 5/8/0/16 | 17/16/16/32 | 17/16/16/32 |
| 7h | 0/2/−4/4 | 0/2/−4/4 | 1/4/−4/8 | 5/8/0/16 | 5/8/0/16 | 17/16/16/32 | 5/8/0/16 | 17/16/16/32 |

Through each of the 64 points pass, on every surface, two (−4)-conics (S = 0, D = 0). In addition:
- a third (−4)-conic over S = D on `7f`;
- elliptic (−4)-curves of degree 4 over S = D on `7b`, `7c`, `7d`, `7e`, `7h`, and over S = −D on `7d`;
- otherwise curves of genus 5, 17 or 49.

Whether the genus-5 lifts with Y² = 0 are fibres of genus-5 fibrations (as in §2) has not been
checked.

## 2. The curves with Y² = 0

See Outcome 2 and `fibres_7g.json`: tangent cells, the four quadric cells, λ and Πλ for each of the
four curves.

## State for resumption

**Complete:**
- `PART4.md` with the referee's interim corrections;
- `curve_catalogue.json` (154 entries, all census checks pass);
- `origin_lines.json`;
- `fibres_7g.json`;
- `hourglass_symdiff.json` (m ≤ 15).

**Rerun from the repository root with `.venv/bin/python`, in this order:**
1. `surfaces/invariants/origin_lines.py`
2. `surfaces/invariants/curve_catalogue.py`, which reads `origin_lines.json`
3. `surfaces/invariants/fibres_7g.py`
4. `surfaces/invariants/region.py`

Together about 3 minutes.

**Half-done or not started, with what to do next:**

1. **δ and Y² of the two-cusp quartic (`7g`).**
   - Done: the plane data and the identity 2δ + I = 40 (`curve_catalogue.py`, `singular_plane_curve`).
   - Next: local analysis at the cusps, which are A₁ points of X_A. Lift the cusp branch
     (t², t³) to the cone x_a² + … over the triple point, and find its strict transform and which
     branches separate on the node curve.
   - H_Y must be taken as the annihilator of the census relation space N(C), not as the span of the
     masks: the normalisation has genus 1, so masks do not generate it.
   - A Puiseux-based extension of `analyse` to singular plane points is the general tool.
2. **The `7d` quintic** X(X′² + 1)² = 4X′(X′² − 1).
   - It is stored in the Kummer chart of `surfaces/quotients/hits_obstruction.py` (type 'b', the
     parametrisation t ↦ (1/R₂(t), t)).
   - First express the cells in that chart (`surfaces/quotients/arrangement.py`, `kummer_gauss.sage`)
     to get the curve in (m:S:D). Then apply the same singular-point analysis as for the quartic.
   - Known so far: 8 components of genus 1 over Q(i), and b = 4 (referee of the quotients track).
3. **Lattice enumeration to K·D ≤ 16** (task 1c of the round).
   - Brute force on `surfaces/picard/inv_<name>.json` is infeasible beyond K·D ≈ 8–10. The invariant
     lattice of `7b` has rank 32. On the slice K·D = d, the vectors with −D² ≤ 2 + d number roughly
     5·10⁻¹¹·(d²/16 + d + 2)^{15.5}: about 3·10⁷ at d = 8, 2·10⁹ at d = 10 and 3·10¹³ at d = 16.
   - Feasible now: d ≤ 8 by the slice CVP method of `surfaces/picard/enumerate_cvp.py`. That script
     needs `sat_<name>.json`, which is not in the repository; `inv_<name>.json` serves, since
     L_orb = L^Gal except on `7a`.
   - Needed for d ≤ 16: decompose by characters of G. A component of the lift of a plane curve with
     relation space N has its class in ⊕_{T∈N} NS_T: the trivial piece plus the anti-invariant classes
     δ_{C,T} on the double planes W_T, as in `exotic/second/PART2.md` (★★). Enumerate per N (dimension
     6 − r) and per d with 2^{r−1}d ≤ 16. Then add the P₀ conditions of §1: Y·L ≥ |H_Y ∩ H_L| for the
     components L through a point of Y.
4. **Non-bigness of Ω on the resolved hourglass.**
   - Known: the 16 quarter points alone kill every G-invariant form for m ≤ 15
     (`hourglass_symdiff.py`, quarter-only mode).
   - Partial structure:
     - In the expansion along the special fibre {P_λ} × H₂, the quarter conditions at the four points
       (P_λ, Q_λ^{(j)}) act layer by layer in the H₁-weight E₁, on sections of K^{m−a} on H₂.
     - A layer alone does not vanish: the pure layer E₁ = 0 only forces vanishing to order 3m at four
       points, against 16m sections.
     - The coupling comes from the H₁-jets at P_λ of the finite-dimensional spaces H⁰(H₁, K^a).
   - Not found: a uniform-in-m argument. Candidates:
     - (a) a filtration by H₁-weight in which the quarter conditions become triangular;
     - (b) a movable curve class γ on P(Ω_X̃) with O(1)·γ ≤ 0, built from the (−4)-curves and the
       special fibres;
     - (c) blockwise elimination by torus weight, which would take the computation to m ≈ 25 as
       further evidence.
5. **Translating the bounds for curves through a point x₀ over P₀** (task 1b).
   - The immediate facts:
     - Y contains a union of H_Y-cosets of the 64 points, with Σ mult = 2^r·mult_{P₀}C;
     - Y·L_ℓ(x₀) ≥ |H_Y ∩ H_ℓ| for each line component L_ℓ(x₀) ≠ Y;
     - K·Y = 2^{r−1}d, and Y² lies in the region of `PART4.md` §1.1.
   - These are stated here but not written up further.

No job is running.
