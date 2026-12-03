# Referee report on genus one on the nine-square surface

**Confirmed with stated caveats.** The node criterion (N), the vanishing criterion, the cubic leaf classification and the multiplicity inequality survive review. The original component-degree proof missed a factor of two for cell-line images. The source now uses the corrected proof. The two large off-node dimensions, 226 and 69, have been certified over the rationals. The twisted quartic forces a web condition. Excluding curves in that web is a separate step. This review concerns the [genus-one report](../../nine/genus-one/REPORT.md), with the [rational-curve classification](../carlson-second/REPORT.md) and [degree bound](../genus-one-degree-bound/REPORT.md) as established inputs.

| Claim | Verdict | What can be cited |
|---|---|---|
| (N), Proposition 3.3 | Confirmed with stated caveats | The weighted multiplicity criterion holds even for branch-line images. Use the degree formula below. |
| Cubic and Theorem 7.7 | Confirmed | Every genus-one curve has $m_B\ge m_A$. The nonexceptional rational curves with $m_B\le m_A$ are the 128 conics. |
| Twisted quartic and Theorem 7.2 | Confirmed | The quartic is unique up to scalar off the nodes. Its exceptional orders are $(-1,-1,-2)$ at types $(A,B,O)$. |
| Dimension scan and Riemann–Roch | Confirmed with stated caveats | Exact lifts close the characteristic-zero lower bounds for 226 and 69. Thresholds for guaranteed global sections are $47,63,79$. |
| Impact on degrees $6$ through $152$ | Confirmed with stated caveats | Each of the 147 degrees has an integer profile passing the stated numerical tests even after applying the two differential criteria. |

The geometric propositions reviewed below have status **written proof, independently refereed** with the corrections stated here. Finite polynomial and rank checks have status **computer algebra / numerics only**. All geometric statements are over an algebraically closed field of characteristic zero. The complex-analytic input to the dimension lower bound may be applied over $\mathbf C$ and transported by base change. The classification of genus-one curves on this surface remains **open** in the sources under review.

Write $W$ for the minimal resolution of $V$ and $h$ for its pullback of the hyperplane class on $V\subset\mathbf P^8$. For a nonexceptional irreducible curve $C\subset W$, let $d$ be the degree of its reduced plane image and $m_P$ the multiplicity of that image at $P$. The sums $m_A,m_B,m_O$ run over the two points $(0:1:0),(0:0:1)$, the two points $(0:1:\pm1)$ and the four remaining triple points, respectively. All 32 exceptional curves over a given point have the same order for each tensor character.

## 1. Pole order and degree on one component

The order of a rational symmetric tensor at a prime divisor of the smooth resolution $W$ is the minimum order of its coefficients in a regular frame of the ambient locally free sheaf. It is independent of the frame. The twist is trivialized locally. In particular this order can be tested before restricting to any curve. Coefficients in a logarithmic frame would give a different test.

For (N), choose two independent vanishing forms as plane coordinates $A,B$ after dividing by a nonvanishing cell. At the generic point of an exceptional component, use $A=t^2,\ B=t^2s$ after an étale extension of the directional coordinate. The three vanishing roots have order one, and their ratios have nonzero generic values on this chart. If the denominator contains $e$ factors through the triple point counted with exponents, the combined root and denominator order is $|T\cap g|-2e$. A numerator homogeneous of plane order $D$ contributes to the coefficient of $dt^{m-l}ds^l$ at order

$$
2D+m+l+|T\cap g|-2e .
$$

Indeed $dB=s\,dA+t^2ds$. For fixed $l$ these exponents are distinct as $D$ varies. The first nonzero angular coefficient is exactly the multiplicity of the radial root in the binary tangent form. Thus order at least $\mu$ requires divisibility of $P^{(D)}$ by $(A\,dB-B\,dA)^{2e-m-|T\cap g|-2D+\mu}$ whenever the exponent is positive. Other factors are common units. Testing at the generic point suffices on the smooth resolution. The uniformizing chart $\xi=(\zeta,\zeta s)$, $Z=\zeta^2$, likewise gives exponent $(d+2l-m)/2$ for a degree-$d$ coefficient on the smooth double cover, proving §2.3 and its one-node condition count.

**Correction to §§1, 3.3 and 5.5.** Let $n$ be the degree of the map from the normalization of a nonexceptional $C$ to that of $\Gamma$. Factor the plane map through $Y=\mathrm{Bl}_8\mathbf P^2$. The blow-up chart just used gives $f^*e_P=2\sum_{x\mid P}E_x$ for the exceptional line $e_P$ of $Y$. Equivalently, at the nodes the pullback of the ideal of $P$ becomes invertible on $W$. Away from the nodes it is already invertible. The image of $C$ on $Y$ is the strict transform of $\Gamma$. Its intersection with $e_P$ is $m_P$, including all local branches with their multiplicities. Projection formula gives

$$
2h\cdot C=nd,\qquad 2\sum_{x\mid P}E_x\cdot C=n m_P .
$$

Off the branch lines $n=256/N'$ for $N'$ components. On a branch line the reduced fibre has only 128 generic sheets and $n=128/N'$. For example, each of the 16 elliptic components over $m=0$ has $h\cdot C=4$, whereas the printed $128d/N'$ gives 8. The same factor occurs in both terms of the vanishing criterion. The separate treatment of cell lines in the previously refereed degree bound already suffices there.

More precisely, for a tensor of degree $m\ge1$, twist $-jh$ and pole bounds $p_P$ (negative bounds impose zeros), its induced tensor on the normalization is a section of a line bundle of degree

$$
m(2g-2)+\frac n2\left(\sum_P p_P m_P-jd\right).
$$

Strict inequality in the parentheses suffices in genus one and weak inequality suffices in genus zero. In genus one at equality the induced section is zero or nowhere vanishing. Outside the branch lines, separability converts tangential vanishing upstairs to vanishing of the plane numerator along $\Gamma$. For the stated refinement in Proposition 3.3, first *clear denominators* as an identity of tensors, then restrict. If $z^T$ is generically nonzero on $C$, the numerator vanishes tangentially even when a denominator vanished along the image. A plane image contained in $z_c=0$ with $c\in T$ is treated separately. The nonexceptional hypothesis is essential to define $d,m_P$.

## 2. The cubic, its leaves and their lifts

Carlson gave the cubic and its rational first integral in the companion repository, `experiments/research-pairing/round16_moonshot/moonshot_m3_bombieri_lang/MOONSHOT_M3.md`, §§10.4 and 10.6. Including the line at infinity gives 13 projective lines. [Sources and attribution](../../literature/NOVELTY.md)

For $w=x\times dx$ the reduced numerator is $\sum_i x_i w_i^3$. Its denominator is the product of the four axis cell roots, the centre form and the four diagonal cell forms as in §7.5. Direct substitution in ramified charts checks regularity along all nine branch lines and exceptional orders $(+1,-1,0)$ at $(A,B,O)$. These yield the signed inequality $m_B-m_A<0$ forcing a cubic leaf in genus one (equality suffices in genus zero). In particular all sixteen elliptic components over the centre line have $(m_A,m_B,m_O)=(2,2,0)$.

For completeness work in the function field of any nonlinear plane curve with $a=x_1/x_0,\ b=x_2/x_0,\ p=db/da,\ u=ap-b$. Then $du=a\,dp$. If $p$ or $u$ is constant the curve is a line, by the characteristic-zero constant-field property. In particular $p,u,p^2-1,u^2-1$ are nonzero elements of this field. The checked identity of §7.5 makes $\kappa_3=p^2(u^2-1)/(u^2(p^2-1))$ constant exactly when $M_3=ap(1-p^2)+u(u^2-1)=0$. Level 1 would give $u=\pm p$ and hence $a=\pm1$. The preceding nonconstant-coordinate argument excludes levels 0 and infinity. The tangent image belongs to the irreducible quartic obtained by coordinatewise inversion from the smooth conic $Y_0^2=\lambda Y_1^2+(1-\lambda)Y_2^2$. Inversion is birational on the torus, and no coordinate line divides this quartic. In $k(p,u)$ one recovers $a=du/dp$ and $b=ap-u$. This recovers the normalized curve from its dual. Equivalently by biduality its parametrization is precisely $(Y_0^3:-\lambda Y_1^3:-(1-\lambda)Y_2^3)$, from differentiating the dual quartic. This basepoint-free, birational cubic map from a conic has degree-six image. The converse follows by taking the tangent of that image. No assumption on distinct web directions has entered, so this includes discriminant curves and envelopes.

A line with dual point $c$ is integral iff $(c_0^3,c_1^3,c_2^3)$ is proportional to $c$. All its nonzero coordinates therefore have the same square. Up to common scale this gives exactly 13 points, the nine cell lines and the four lines $S=0,D=0,S=\pm D$. All removed axis-cell factors were already in this list. The genera over the cell lines are $17,5,1$ for an axis cell, a diagonal cell and the centre. Over $S=\pm D$ there are five parity blocks, rank four and genus five. The conics over $S=0,D=0$ have $(m_A,m_B)=(1,0)$.

**Lemma 7.6.** The two axis sections $Y_0^3\mp\lambda Y_1^3$ already give twelve distinct simple zeros on the normalization. At each at least one other cell section is nonzero, so the parity vector is nontrivial modulo the all-ones vector. Tame Riemann–Hurwitz gives $g=1+2^{r-2}(b-4)\ge5$ since $b\ge12$ and $r\ge1$. This suffices for Theorem 7.7 independently of any scan over $\lambda$.

**Supplement to the claimed constant branch count** (**written proof, unrefereed**). The script in the subject takes discriminants of individual cell forms and computes pairwise gcds at the generic parameter. These tests alone miss collisions of roots belonging to different forms after specialization. The following calculation closes that point.

- The four axis sections have six simple zeros each, and the centre has two triple zeros. For a diagonal cell, change the signs of $Y_1,Y_2$ to write its section as $Y_0^3-\lambda Y_1^3-(1-\lambda)Y_2^3$. At a multiple zero the cubic and conic gradients are proportional. All nonzero coordinates must be equal, and no proper nonempty subset of the weights $(1,-\lambda,-(1-\lambda))$ sums to zero. Thus $(1:1:1)$ is its only multiple zero. Its multiplicity is exactly two because the Hessian of the cubic minus $3/2$ times the conic there is three times the nondegenerate diagonal form of these weights, nonzero on the quotient of the tangent space by the radial line. Four simple zeros remain.
- At infinity, $Y_0=0$ gives $(x_1/x_2)^2=-(1-\lambda)/\lambda$, which is finite, nonzero and different from one. In the affine plane, the absolute coordinate patterns of arrangement intersections, up to independent signs and exchange, are $(1,0),(1,1),(1,2)$. Here “absolute” just lists the rational representatives up to signs. The first requires $\lambda=1$ or $0$. For $(a,b)$ with $ab\ne0$, set $U=\lambda(Y_1/Y_0)^2$. Then $U^3=\lambda a^2$, $(1-U)^3=(1-\lambda)b^2$ and $Y_1/Y_0=-a/U$, $Y_2/Y_0=-b/(1-U)$. At $(1,1)$ the resulting equation is $3U(U-1)=0$. At $(1,2)$ it is $3(U-1)(U+1)^2=0$. The admissible root $U=-1$ gives $\lambda=-1$ and $(Y_0:Y_1:Y_2)=(1:1:-1)$. The diagonal cell at this crossing has even contact. Exchanging the axes gives $\lambda=2$, and sign changes give the other points. Hence odd zeros from different cells never coincide. This also proves that the sextics avoid the eight triple points.

There are consequently $b=4\cdot6+4\cdot4+2=42$ distinct odd places, all with singleton parity support. All nine singleton vectors occur, so $r=8$ modulo the all-ones vector. The reduced lift is connected and has genus $1+64(42-4)=2433$. The theorem only needs the lower bound above.

## 3. The twisted quartic

The bidegree $(9,4)$ numerator has 63 integer coefficients. Its weight after multiplication by $z_{00}$ and division by $\prod\ell_c^2$ is $-1$ in the root coordinates, as required for the twist $-h$. The ordinary ramified charts give no divisorial pole off the nodes. Direct blow-up substitution gives poles of order one at each component over A and B, and two over O. For a tangent line $b=ap-u$ the numerator contains $(a^2-1)(b^2-1)$, and after division has degree five in $a$. Each of the four removed linear forms generates a prime ideal in the incidence ring because on its zero plane the incidence equation is a rank-two irreducible bilinear form. Their individual generic vanishing therefore proves divisibility by their product in the homogeneous ring. These four lines account for the alternative in Theorem 7.2. The theorem treats the centre line separately. [Explicit coefficients](../../nine/genus-one/data/explicit_forms.json)

Thus for an irreducible nonexceptional curve of genus at most one with $m_A+m_B+2m_O<d$ its image is a cell line or a leaf of the reduced quartic web. In genus zero one may also allow equality in the degree argument. No classification of the quartic's nonlinear leaves enters this assertion.

## 4. Dimension audit

The plane numerator representation follows from the flag incidence relation $x\cdot w=0$ and the Euler sequence. Removing one standard monomial factor $x_0w_0$ gives a basis over the integers. Near one cell $f=w_{\rm loc}^2$, so a term with $k$ normal differentials has numerator valuation $2\,\operatorname{ord}_f+k+[c\in T]-2e_c$. This recovers (L). The line-sampling polynomials have degree at most $a+m$ in the line coordinate, and the node radial coefficient of plane order $D$ has degree at most $D+m$ in the direction parameter. The sample counts fit within the prime field and exceed these bounds. Coordinates used by the rank code are integral. Its blocked products of modular residues use chunks below the $2^{53}$ integer limit for binary64, including its short triangular dot products.

Consequently each modular nullity is an **upper** bound over characteristic zero. It gives exact vanishing when zero. A matching number of independent exact forms or a matching characteristic-zero lower bound proves equality. The 51 orbit representatives cover the 256 characters of the specified parity in each full scan.

An independent matrix uses the basis excluding $x_2w_2$ and the chart $x=(-is-j-f,s,1)$, $w=(1,i+v,j+f-sv)$ with $v=df/ds$. In the substituted numerator the coefficient of each $f^u v^k s^b$ with $2u+k<2e_c-[c\in T]$ must vanish. Exact FLINT ranks modulo 65521 reproduce every character orbit of the source scans for $(m,n)=(3,0),(4,-1),(4,0),(5,0),(5,-2)$, with total nullities $1,1,16,12,0$. This computation uses full coefficients in the line coordinate and a different prime from the source solver. [Independent matrix](upper.py)

- The dimensions $1,16,12$ in untwisted degrees $3,4,5$ match explicit characteristic-zero lower bounds. For the 16 there are six independent stored numerators in the trivial character and the $4+2+4$ translates of three nontrivial-character representatives. For the 12 there are $2+4+2+4$ translates of four representatives. The cubic spans its character. Distinct characters give independent forms.
- The negative-twist vanishing entries are conclusive, including twist $-2h$ through degree six. Degree one follows also by multiplying into the untwisted space. For twist $-h$ the unique sections in degrees four and seven are $\tau$ and $\tau\omega_3$ up to scalar. In degree eight the space with uniform pole bound two is spanned by $\tau\omega_4$, and the space with uniform pole bound one is zero. Nonzero products of these tensors remain nonzero in the generic symmetric algebra.
- For the two large totals, the source scans give the upper bounds and this review supplies the matching lower bounds. For each of the 23 positive orbits at $(m,n)=(6,0)$ and ten positive orbits at $(8,-1)$, reconstruct a modular echelon basis by CRT and rational reconstruction. Test each lifted polynomial directly over the integers in all nine ramified charts. The coefficients in the pivot columns certify linear independence, since the rational echelon vectors restrict to the identity there before clearing row denominators. Summing the certified dimensions with orbit weights gives **226 and 69 over characteristic zero**. A failed reconstruction would not establish a lower bound. [Reconstruction and exact verification](lift_ranks.py)
- On each such rational basis, take the coefficients below the desired exceptional order in all eight node charts. Within a character the denominator and root units are common to every basis element, so they can be omitted from this rank computation. The integer matrices give dimensions $226,30,0$ for pole bounds $3,2,1$ at $(6,0)$ and $69,14,1,0$ for bounds $4,3,2,1$ at $(8,-1)$.

**Riemann–Roch.** On the smooth cover $Z$ use $K_Z^2=1152$, $c_2(Z)=768$, $K_Z=3h$ and $h^2=128$. In the invariant Euler characteristic, holomorphic Lefschetz contributes $256(-1)^m(m+1)/4$ before division by two. At each fixed point the tangent action is $-1$ and the pulled-back line-bundle fibre is invariant. The dual $H^2$ vanishes for $m>2+2j/3$ by polystability of the tangent bundle in the ample canonical polarization and semistability of its symmetric powers. Counting the linear conditions on local jets subtracts at most $256\,\mathrm{cond}(m,p)$ from the space of sections. For $p=0$ write the loss per node as

$$
\sum_{k=1}^{\lfloor m/2\rfloor}
\left[(m-2k+1)(m+1)-\max(m-3k+1,0)(m-k+1)\right].
$$

The resulting lower bound is cubic on each residue class modulo six. Checking the four forward-difference coefficients on each class proves positivity for the entire indicated tails. For twists $0,-h,-2h$ the first guaranteed degrees are respectively $47,63,79$, with lower bounds $8448,20736,35328$. Off the nodes the thresholds are $7,10,12$. These are existence guarantees. The section $\tau$ in degree four illustrates how early an actual section can occur.

**Positive-twist validation.** A modular upper bound equal to the Riemann–Roch lower bound proves the corresponding dimension over characteristic zero. The six displayed entries at twist $+6h$ pass this test. At $(m,n)=(1,5)$ rational reconstruction gives 1,312 sections and the exact exceptional jet test gives 554 vanishing on $E$. The latter sheaf on $V$ has Euler characteristic 544. Its $H^2$ agrees with that of the reflexive sheaf because the quotient has finite support, and vanishes by the slope computation with $j=-5$. Thus $h^1=10$. The original comparison of upper and lower bounds alone could not give this conclusion. Serre vanishing for large positive twist here applies on $V$, where $h$ is ample. Its pullback to $W$ has zero intersection with the exceptional curves.

The same rational tests certify the following triples of dimensions (off the nodes, regular, vanishing on $E$). In degree one at twists $+3h,+4h$, the reflexive Euler characteristics are 288 and 736 and $H^2=0$. Hence $h^1$ is respectively 28 and 1.

| Degree | $+3h$ | $+4h$ | $+5h$ |
|---|---|---|---|
| 1 | 316, 316, 2 | 737, 737, 102 | 1312, 1312, 554 |
| 2 | 1107, 464, 10 | 2064, 1312, 244 | 3216, 2448, 1168 |

## 5. What follows in the degree range

The three Miyaoka quadratics leave 2,167 pairs $(d,S_1)$ for $6\le d\le152$ after substituting $S_2=S_1^2/8$. The two pairs $(6,2)$ and $(7,3)$ satisfy $2S_1<d$ and hence force the quartic web condition for every allocation. They are **not excluded** by Theorem 7.2. For every one of the 147 degrees there exists a balanced integer profile satisfying the three quadratic tests with its actual $S_2$, all nine line Bézout inequalities, $m_B\ge m_A$ and $m_A+m_B+2m_O\ge d$. These are numerical profiles. The existence of plane curves realizing them is a separate problem.

The assertion in §§9.1–9.3 that survivors are all nearly equidistributed should be restricted to the upper end or given an explicit variance bound. At $d=20$ choose multiplicities $(2,2)$ at A, $(10,2)$ at B and $(2,2,2,2)$ at O. Then $S_1=24$, $S_2=128$, the Bézout and Miyaoka tests all pass, and the maximum multiplicity is five times the minimum. The sum bound $S_1\le3d$ used in this scan applies to non-cell-line images. The centre line itself has $(d,S_1)=(1,4)$.

For applications of §8, a nonzero induced symmetric differential on an elliptic normalization has no zeros. At a triple point the ambient value of Carlson’s regular quartic $\omega_4$ on the exceptional curve is a section of the fourth conormal power. This follows generically from the node chart of the [second Carlson review](../carlson-second/REPORT.md) and holds everywhere by restriction to the smooth exceptional curve. Thus a branch with nonzero induced quartic meets the exceptional curve transversely. In the non-cell-line orbit intersection computation this justifies $r=N_1$. Taking degrees of the divisor identity for the restricted quartic gives Riemann–Hurwitz. The identity at each individual place gives additional local constraints. A full genus-one classification would require further information about the quartic leaves or other sections.

## Findings and scope

- **Defects affecting reuse.** Use the component degree in Proposition 3.3, the nonexceptional qualification in Theorem 7.7(2), and the distinction between forcing a web and excluding a curve. Rank upper bounds need lower witnesses before they are quoted as dimensions over characteristic zero. The pairwise-collision step missing from the sextic script has a direct repair above.
- **Uncertain concerns.** No outstanding geometric concern about (N), Theorem 7.2 or either part of Theorem 7.7. The generic-case scans in degrees four and five that use Magma are separate work. Neither they nor the uncompiled Lean draft are a dependency of these results.
- **Optional exposition.** In §5.3 the evenness for any even number of triple points follows at once from the displayed divisor classes. Ruling out a single group of 32 also requires that $h$ is primitive modulo two. For instance, under simultaneous resolution of a smoothing of these ordinary nodes the hyperplane class specializes from a smooth complete intersection, where weak Lefschetz makes it primitive in integral cohomology.

## Statements for Lean

The [source draft](../../nine/genus-one/lean/Statements.lean.draft) contains the cleared first-integral identity and the quartic substitution. The identities $U^3=\lambda a^2$, $(1-U)^3=(1-\lambda)b^2$ and the two small crossing polynomials above would complete the finite collision check. The unbounded Riemann–Roch tail only needs six cubic polynomials per twist once the geometric input and the local jet count are provided. No Lean compilation is claimed here.

## Reproduction

Run at the repository root with Python 3, python-flint, NumPy and SymPy. All checks use exact arithmetic. The modular solver uses its fixed default seeds, and the independent chart tests are polynomial identities without sampling.

~~~sh
python3 -B reviews/nine-genus-one/forms.py
python3 -B reviews/nine-genus-one/upper.py
for m in 1 2; do
  for n in 3 4 5; do
    env OPENBLAS_NUM_THREADS=1 python3 -B reviews/nine-genus-one/lift_ranks.py "$m" --twist "$n" --filtration
  done
done
env OPENBLAS_NUM_THREADS=1 python3 -B reviews/nine-genus-one/lift_ranks.py 6 --filtration
env OPENBLAS_NUM_THREADS=1 python3 -B reviews/nine-genus-one/lift_ranks.py 8 --filtration
~~~

[forms.py](forms.py) checks the finite numerators in ordinary ramified charts. It also runs [counts.py](counts.py), which checks the cubic identity and collisions, the Riemann–Roch tails, character orbit totals, and the 147 degree witnesses, together under a second. [upper.py](upper.py) took 8 seconds for the five independent modular scans. [lift_ranks.py](lift_ranks.py) reuses the source solver to propose basis vectors. Its exact characteristic-zero membership and filtration tests use the separate divisor charts. The six positive-twist runs took about 10 seconds in total. Degrees six and eight took 28 seconds and 2 minutes 2 seconds, single-threaded, excluding queue time.

## Next

1. Cite the signed multiplicity criterion and $m_B\ge m_A$ with the component-degree proof.
2. Keep the 147 degrees in the search until a leaf exclusion or another independent restriction removes them.
