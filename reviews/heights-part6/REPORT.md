# Referee report on the low-genus census in Part 6

| Claim | Verdict | What may be cited |
|---|---|---|
| (a) Six-mark anomalies through plane degree four | **Confirmed with stated caveats** · `conditional` | On the positive distinct-entry chart of $T_6$, the 16 lifts of $J_0$ exhaust the anomalies in these degrees, assuming the prior exclusions over lines, over conics, and of constant relations supported on at most two marks on an admissible anomalous curve. Degree three also uses the separately refereed Part 3 enumeration. |
| (b) Conics on $X_9$ | **Confirmed** · `written proof, independently refereed` | Over $\mathbf C$, all geometrically integral conics in $X_9\subset\mathbf P^8$ are the 64 components over $S=0$ and the 64 over $D=0$. |
| (c) Low genus through plane degree three | **Confirmed** · `written proof, independently refereed` | No geometrically integral curve of geometric genus at most one with plane image of degree at most three meets the distinct nonzero chart of $X_9$. |
| (d) Rational images through degree five and in degree seven | **Confirmed** · `written proof, independently refereed` | No geometrically integral rational curve on $X_9$ meets that chart with plane image of degree at most five or with plane image of degree seven. |
| (e) Quartic classifications | **Confirmed with stated caveats** · `written proof, independently refereed` | Five orbits with square binary quartic restrictions on all nine cell lines. Omitting one line of corner, side or centre type gives 115, 74, 74 templates and 29, 21, 26 tabulated integral quartic orbits, respectively. Five centre rows belong to the two even families, leaving 21 centre orbits outside the families. |
| (f) Profiles (132,134,314) | **Confirmed with stated caveats** · `computer algebra / numerics only` | Exact algebraic certificates give plane genera (16,34,34) and component genera (277,565,565) on the full nine-root pullback. Each has relative degree 16 and nine branch places. The plane equations are the nonboundary relation factors of the specified profiles. |

The subject is the pinned [Part 6][p6] of the heights project. Coordinates below are $(r:t:z)=(m:S:D)$, with $L_{ij}=r+it+jz$. Omissions of corner, side and centre type refer to the index grid $(i,j)$. All degree, genus and irreducibility statements are geometric in characteristic zero. The chart in (b) is unrestricted. In (c) and (d), the distinct nonzero chart is the complement of the zero-cell and equal-cell lines. The positivity assumption in (a) gives the smaller real chart used in Part 3. [Part 3][p3] · [Takeover digest](../../prior/heights/REPORT.md)

## Defects

- **The original takeover digest overstated the genus bound in C10 and C11.** The quartic, quintic and septic arguments exclude a rational root lift. They treat the branch budget $b\le3$ over a rational normalization. The Hurwitz formula gives genus one at $b=4$, and Part 6 leaves four-branch cases unresolved. The digest now gives the rational exclusions. [Takeover digest](../../prior/heights/REPORT.md) · [Part 6, §2][p6]
- **Five of the 26 centre rows belong to the two even families.** The reconstruction includes both values at infinity, which are geometrically integral. Family 113276 gives centre equation rows 4 at $p=-1,3$ and 8 at infinity. Family 119883 gives rows 5 at $p=1/3$, 14 at infinity and 15 at $p=1/2$. Row numbers here count the equations from one and skip the two family entries. I checked for all overlaps by comparing the coefficients of each equation with those of all board transforms of both families over $\mathbf Q[p]$, including the projective parameter at infinity. This gives 21 centre equation orbits outside the two families. The two-family union and the template counts agree with the source. [Reconstruction][reconstruct] · [Centre equations][centre] · [Overlap check](quartic_restrictions.py)
- **Two uses of “square” need separate tests in downstream searches.** The computed property is that the *equation of the curve* restricts to a square binary quartic up to scalar on a cell line, $F\vert_{L_{ij}=0}=c q^2$. This checks even *total* intersection multiplicity at each plane point. A cell ratio being a square in the function field of the normalization requires even valuations on each branch and trivial square class, including the possible unramified classes in positive genus. For instance, $J_0$ passes all nine equation tests, but its lift to $X_9$ ramifies over both branches of each node. A seven- or eight-square search may use the lists to generate plane candidates and must evaluate branchwise square classes for the kept cells. [Part 5, §§3 and 5][p5]

## Uncertain concerns

No unresolved proof step was found in the priority claims (b)–(e). The scope of (a) remains conditional on the three named prior inputs. The order-66 differential and its exceptional directions in §3 provide inputs and a proposed enumeration for the counting problem. They supply no new completed census in this part. [Part 6, §3][p6]

## Optional suggestions

- Describe the centre families as one-parameter families of even quartics, as Part 6 does. The constant, linear and quadratic parameter coefficient vectors are independent in each family, so their spans are planes in the projective space of quartics. For a fixed labelled omission, restore the cell labels under the same board symmetry that carries the stored orbit representative into the chosen chart. The reconstruction canonicalizes under the full board group even when the omitted line is fixed in the solver. [Gluer][gluing] · [Reconstruction][reconstruct]
- In the prose for (b), name the three possible pairs $(\deg B,\deg(\Gamma/B))=(1,4),(2,2),(4,1)$. Distinguish the embedding degree of a curve on the root surface from its plane image degree, especially when comparing to Auel–Singer's Remark A.2. [Part 6, §2][p6] · [Auel–Singer, Remark A.2](https://arxiv.org/abs/2609.09351)

## Mathematical audit

### (b) and (c): degree, lines, conics and cubics

The coordinatewise square map on $X_9$ is finite. Its three plane coordinates are linear combinations of the squared coordinates, so the pullback of a plane hyperplane is $\mathcal O_{X_9}(2)$. Restricting to an integral curve and taking degrees gives $2\deg_{X_9}\Gamma=\deg(\Gamma/B)\deg B$. For a conic in the embedding, its plane image therefore has degree 1, 2 or 4. On a non-cell line the number $b$ of distinct meeting points with cell lines gives square-class rank $b-1$. To reach $b\le4$ a line must contain at least two of the arrangement crossings. The line replay treats those lines and also handles the cell lines by omitting the identically zero root. Each step-zero line has three distinct meeting points and relative degree four. Its 64 components consequently have embedding degree two and genus zero. The centre line has genus-one components of degree four, and the other cell lines have genus greater than one. [Part 5, §3][p5]

For a plane curve contained in none of the cell lines, normalize it and let $n$ be the degree of one Kummer component. Inertia has order two at each of the $b$ places where some cell ratio has odd valuation, so Hurwitz gives $g=1+n(g_B-1)+nb/4$. At any plane point some cell line misses the point. Thus the ramified places are exactly those with some odd cell contact at the individual branch, and on an elliptic base an unramified lift forces every cell contact even. This immediately excludes a smooth cubic. A rational lift of a plane quartic of relative degree one also forces all contacts even, and each of the five all-square quartic orbits has positive plane genus. That excludes the last possible conic image in (b). [Part 5, §3][p5] · [All-square quartic log][quarticchecks]

A smooth plane conic is branched in the root cover at every arrangement crossing on it, because at most one incident line can be tangent. Away from the selected crossings a residual simple intersection contributes a place of its own. The conic enumerator bounds the number of such places below by assuming enough of the still-unmet lines are tangent. A smooth conic admits at most two tangents through a point, which justifies removing the impossible concurrent tangent sets. Choosing a subset of the actual extra tangents of size equal to the necessary lower bound ensures that a genuine conic is represented. The 21 representative systems have empty smooth locus. I rebuilt these ideals in Singular using a general symmetric primal matrix, with incidence, prescribed normal direction at known tangencies, dual tangency at the other lines and an inverse for the determinant. This uses the enumerated incidence data but neither their linear kernels nor the source conic elimination code. [Conic enumerator][conicenum] · [Independent check](conic_ideals.py)

A rational integral cubic has at most one singular point and at most two branches there. With at most four branch places and odd total contact on all nine lines, at least three places must have multiple odd contacts. A multiplicity-two branch of a cubic can have at most one odd contact, on its tangent. Thus every selected multiple support is accounted for by a smooth branch meeting all incident lines to order one, with a possible even order two on one of three lines. An order-three tangent fits the order-one condition and leaves an even residual double. Two selected branches at one point impose singularity. There can be at most one unrecorded singleton, and its line has even assigned total by parity. Consequently each line with assigned total one has an even residual quadratic and must pass the discriminant test. The 128 assignments reduce to 27 symmetry orbits, all empty after saturation. [Cubic systems][cubic] · [Cubic elimination][cubicideals]

### (d): rational quartic, quintic and septic images

On a rational normalization, a rational root component requires $b\le3$. A multiple support determines an arrangement crossing, and any incident line absent from the support has positive even contact at that branch. These observations justify the contact load and local $\delta$ bounds in the multiset enumeration. A repeated support for $b=2$ gives even aggregate contact on its crossing or at most one potentially nonsquare restriction. For $b=3$, the nine orbits with at most one potentially nonsquare restriction are also contained in the omission classification. Its only rational examples, up to symmetry, have three ordinary nodes on arrangement crossings. Each branch is transverse to at least one incident line, supplying at least six places. The remaining 21 orbits use three distinct branch parameters placed at $0,1,\infty$. For three pair masks supported on three lines, concurrence would give even aggregate contact and put the pattern in the omission cases. The three lines are therefore coordinates, and each complementary branch evaluation must be nonzero. For one pair and two singletons, a third line independent of the pair has nonzero value at the pair crossing. These facts justify the normalizations and the leading-coefficient cases in the square equations. All 21 ideals are the unit ideal over characteristic zero. [Branch masks][masks] · [Three-branch ideals][threeload]

In odd degree and with at most three places, all three supports must be disjoint triples covering the grid. A diagonal triple intersects every other triple of size three, so the partition is the three rows or the three columns, in every odd degree in question. Take rows. On the normalization the three row pullbacks share one linear factor $\ell_i$, and their remaining factors are squares. The square roots define a nonconstant map to $A^2+C^2=2B^2$. A constant map would make $(r+it)/z$ constant and the plane image linear. After removing the common factor of the three root forms, their degree is twice the degree of the map to this conic, hence it is two in both degree five and degree seven. Writing $u=A+C,\ v=A-C,\ w=2B$ gives $u^2+v^2=w^2$. The row step is proportional to $uv$. The parametrization $u=2XY,\ v=X^2-Y^2,\ w=X^2+Y^2$ gives the harmonic zero set $0,\infty,1,-1$. Thus in degree five $z$ is proportional to $\ell_i$ times a harmonic quartic, and in degree seven it also has a squared linear factor.

For degree five a repeated zero of $z$ would be a zero of all three distinct $\ell_i$. For degree seven the odd zeros are obtained by toggling the row singleton in the harmonic four-set. Five distinct odd zeros would require three harmonic deletions, as in degree five. Given two such deletions, normalize the common triple to $\infty,0,1$, the fourth point of one quartet to $-1$, and the other to (2) after inversion if needed. The three remaining quartets give cross-ratios $-2,-1/2,1/4$ under suitable orderings, none in $\{-1,2,1/2\}$. If degree seven instead has three odd zeros, the three distinct singletons must be even zeros of $z$, with total multiplicity at least six in addition to the three odd zeros. This requires degree at least nine. [Part 6, §2][p6]

### (e): gluing, irreducibility and genus

At a crossing of $k$ distinct arrangement lines in a common affine chart, the degree-$j$ term of a plane jet is a binary homogeneous form evaluated on the $k$ directions. The restriction agrees for all branches in degree zero. For $k=3$ the first jets obey the unique linear dependency of the directions, and all higher jets can be prescribed by interpolation. The section on the reduced union of $s=8$ or $9$ lines extends uniquely to a quartic by the restriction sequence with kernel $\mathcal O_{\mathbf P^2}(4-s)$. The edge signs give a complete cover of square-value agreements, including when both values vanish. Fixing tree edge signs uses only signs of the line roots. At a triple crossing the first-jet condition is the product of the common signed root value and a linear form in signed derivatives. Splitting on those two factors is exhaustive. More than three forced zeros at crossings gives more than three singular points because at least two lines have positive even contact at each such point. A quartic that is a global square is also excluded. The code only applies its global-square shortcut when one quadratic gives the prescribed roots up to signs throughout the whole linear kernel. [Part 5, §5][p5] · [Gluer][gluing]

The two positive-dimensional centre kernels yield even quartics. Their images under coordinate squaring are conics. A degenerate image rules out geometric integrality of the quartic. On a smooth conic, the three coordinate lines have zero odd contact if tangent and two odd places otherwise, with coincident places counted once. The square classes of two coordinate sections can have identical odd supports only when both sections are tangent, since two coordinate lines share a single point. Thus at least three branch places gives Kummer rank two over the rational conic and genus $b-3$ on the quartic. Checking the conic determinant, coordinate tangencies and coordinate vertices covers all changes of the branch count. No member with an integral rational plane image survives those tests. For the three all-square genus-one bases the genus calculations agree with direct Sage presentations as double covers of a line with four simple branch points. Their exhibited nodes lie on the arrangement, so branchwise parity rules out an unramified root lift. [Centre genera][centregenera] · [All-square quartic log][quarticchecks] · [Sage check](elliptic_quartics.py)

### (a) and (f): six marks and profiles

The six differential restrictions split into blocks for the square-class characters on the base function field. Under the prior short-support hypothesis, two independent constant relations require a four-set in one block or two disjoint triples, with a three-set able to contribute at most one relation. Using branches gives the parity constraints on each block. Summing over the branches gives the aggregate constraints in the mixed solver, so singular candidates can be retained as false positives without losing any genuine curve. The split-prime screen works projectively, by scaling a characteristic-zero root vector to have nonzero residue at a place above the split prime. The exact stages restore the characteristic-zero kernels, saturate by identically vanishing restrictions and use the Wronskians to remove surviving mixed templates. The separating crossings show that no outside mark is in a selected block on those templates. This makes the rank-three witness in the four-block sufficient under the same prior exclusion. The prior inputs concern constant words on $T_6$, including translates, and have no role in the root-cover exclusions in (b)–(e). [Parts 3–4][p3] · [Part 4, §4][p4] · [Prior review][prior] · [Mixed rank log][mixedrank]

In the pure row–column split, Part 4 forces square restrictions on all nine cell lines. Three of the five quartic orbits have rank-five witnesses, leaving the known rank-four $J_0$ and $J_1$ with 16 lifts each from Part 3. At $(t,z)=(3,1)$, $J_0(4,3,1)<0$ and the leading coefficient in $r$ is positive, giving a real root $r>4$. The entries are positive and distinct and the six radicands are positive there. For $r>t+z>0$, $J_1$ is positive since $5r^2>2(t^2+z^2)$. The arithmetic exclusion on $J_0$ uses the prior congruences for primitive boards. With $r$ odd and prime to three, $r^4\equiv1\bmod48$. With $24\mid t,z$, all the step terms vanish modulo 144, leaving $J_0\equiv3\bmod144$. [Part 3, §3][p3]

For profiles 134 and 314, the residual divisor on the connected relation kernel has arithmetic genus 99 by adjunction. The 23 ordinary two-pole nodes and the ordinary triple point subtract $23+3$, leaving genus 73 on its normalization. The finite gradient test removes singularities outside the signed diagonal, and the local diagonal derivatives leave three smooth branches at the finite 2-torsion points. The simultaneous sign involution fixes six branches over the two-pole nodes with third mark a nonzero 2-torsion point, three over the all-origin triple point and those three finite diagonal branches. Hurwitz gives plane genus 34. For the cover rank, the row and column two-descent constraints give the upper bound after adjoining the common ordinate, and the paired smooth-point character tests give rank four with the ordinate independent of the eight root ratios. The contact certificates identify nine odd places in each of the three profiles. Hurwitz then gives $1+16(16-1)+16\cdot9/4=277$ for 132 and $1+16(34-1)+16\cdot9/4=565$ for the other two. [Part 5, §4][p5] · [Part 6, §4][p6]

I also checked the relation-divisor calculation for 132 with the signed diagonal $(P,-P,P)$. The arithmetic genus is 51. The 11 two-pole nodes and the ordinary triple point give normalization genus 37. The triple tangent is squarefree after division by the diagonal direction $u+v$, and the finite order-two tangent splits into the diagonal and a distinct residual direction. The finite gradient system off the diagonal has unit ideal in Singular. At step zero, a nonzero gradient proportional to $(1,3,2)$ would require absolute coefficients proportional to $(1,2,1)$. A zero proportionality factor puts all three marks in $E[2]$. The odd coefficients force the first two marks equal, and the progression then forces the third equal. The sign involution again fixes 12 branches, giving plane genus 16. [Profile check](profile_base_checks.py)

For all three profiles, the boundary factors of the relation polynomial on the centre-one chart are $s$ and $d^2$, where $s=S/m$ and $d=D/m$. The progression divisor has no polar fibre component, and the only moving family with zero finite step is the signed diagonal already subtracted. The line omitted by the centre-one chart has middle ordinate mark in $E[2]$ and opposite endpoint abscissae. The endpoint marks therefore differ by multiplication by $\pm i$, and the full relation reduces to a nonzero Gaussian endomorphism equal to a constant. This gives only finitely many points on that line. [Profile check](profile_base_checks.py)

## Replay log

The replay used the commit `3e0565b9665857be23b8927b15edd0d86205c9d8`, exported into a separate directory. Scripts that read predecessor files used the shipped logs. I generated separate outputs and compared the mathematical records at each replayed stage. The replay used exact arithmetic with SymPy, python-flint, cypari2, Singular 4.4.1p5 and Sage 10.10. Commands ran single-threaded under a 2 GB virtual-memory limit, at niceness 19, with a timeout per job.

To reproduce the input tree, use Bash with `source_repo` set to a clone of the heights project and `replay_dir` set to a new scratch directory. Set `review_dir` to the absolute path of this report's directory. `PYTHON` needs SymPy, python-flint and cypari2. Use a configured executable as `SINGULAR`. Each replay table row is a command argument list following `python -B`, unless another executable is named.

~~~sh
git -C "$source_repo" archive 3e0565b squares/exceptional \
    squares/effective/curves.py squares/effective/sieve.py \
    squares/effective/single-axis-74.csv.gz | tar -x -C "$replay_dir"
cd "$replay_dir/squares/exceptional" || exit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 2000000
nice -n 19 timeout 120 "$PYTHON" -B root_cubic_elimination.py --singular "$SINGULAR"
~~~

| Source replay | Wall time in seconds | Comparison with the pinned output |
|---|---:|---|
| `root_genus.py` | 10.4 | Exact match, including all 60 non-cell crossing lines and nine cell lines. |
| `root_conic_contacts.py --witnesses` and `root_conic_elimination.py` | 5.0, 2.2 | Both exact matches. All 21 contact systems excluded. |
| `root_branch_masks.py` | 8.8 | Exact match for degrees 3, 4 and 5. |
| `root_cubic_contacts.py` and `root_cubic_elimination.py --singular "$SINGULAR"` | 2.3, 15.5 | Both exact matches. All 27 cubic ideals empty. |
| `root_quartic_three_branches.py --singular "$SINGULAR"` | 41.9 | Exact match for all 21 ideals. |
| `quartic_linear_gluing.py --witnesses` | 57.6 | Same 16 witnesses and aggregate counts over all 131,976 sign orbits. The source ships 16 shard summaries. |
| `quartic_linear_verify.py` and `quartic_root_checks.py --singular "$SINGULAR"` | 1.1, 31.9 | Both exact matches for all five quartics, with the three rank-five witnesses in the log. |
| `quartic_linear_gluing.py --omit i --witnesses`, `i=0,1,4` | 21.2, 10.5, 6.6 | All three match after removing the source's timing footers. |
| `quartic_linear_verify.py --omit i`, `i=0,1,4` | 2.7, 1.3, 1.3 | All three exact matches, to `quartic_reconstruct_i.out`. |
| `quartic_omit_checks.py --omit i --singular "$SINGULAR"`, `i=0,1,4` | 15.9, 12.0, 14.1 | All three exact matches, including the two genus-zero quartic orbits and the genus tests on both centre families. |
| `quartic_mixed_masks.py` and `quartic_mixed_masks.py --degree 5` | 0.13, 0.09 | Exact matches to `quartic_mixed_masks.out` and `quintic_mixed_masks.out`. |
| `quartic_zero_mixed.py` | 1.6 | Exact match. |
| `quartic_mixed_screen.py --cap 262144 --witnesses` | 276.4 | All 1,171,456 sign tests. The data match after removing the source timing footer. |
| `quartic_mixed_jet.py` | 86.6 | Exact match, all 1,606 surviving signs in 18 patterns. |
| `quartic_mixed_exact.py --singular "$SINGULAR"` | 159.5 | The complete retry reproduced all 18 characteristic-zero records after removing the source timing footer. The first attempt reached its 300 s outer timeout before completing. |
| `quartic_mixed_factor.py` | 26.8 | Exact match for all 107 kernel records. |
| `quartic_mixed_wronskian.py --singular "$SINGULAR"`, then the four remaining families | 240.1, 406.6 | The first run reached its time limit. Together the runs match all ten records exactly. The second includes a 42 s slot wait. |
| `part6_crosschecks.py --singular "$SINGULAR"` | 64.1 | Exact match to the author's cross-check, including both direct gradient ideals, the specialization factor products and a cubic contact ideal rebuilt by interpolation. |
| `profile_contact_branches.py` with `1 3 2`, `1 3 4` and `3 1 4` | 11.3, 53.5, 96.2 | All three contact logs match exactly. |
| `axis_base_genus.py` with `1 3 4` and `3 1 4` | 9.7, 35.8 | Exact matches, including the tangent cubics, unit gradient ideals and computed genera. |
| `profile_root_rank.py` with `1 3 2`, `1 3 4` and `3 1 4` | 3.1, 1.0, 97.9 | Exact matches to the corresponding rows of `profile_root_rank.out` and `profile4_rank.out`. The third run includes a 60 s slot wait. |
| Absolute factorization with `profile_base_checks.py` | 150.1 | One absolute factor for each profile. The run then failed to establish the genus of 132 by direct Singular normalization. The original assertion omitted the solver's return value from the log, so this run does not distinguish a timeout from an unexpected value. |
| `profile_base_checks.py ../effective --singular "$SINGULAR" --only-132-genus` | 13.2 | Empty gradient ideal, squarefree triple tangent and plane genus 16 by adjunction and Hurwitz. Includes a 6 s slot wait. |
| Boundary factors from the pinned `curves.components` | About 120 | All three return $s$ once and $d$ twice. Includes a 108 s slot wait. |

The Wronskian replay's initial 240 s limit yielded the two isolated rank witnesses and the four family records with signs 20, 52, 79 and 340. To replay the other four records, use the same pinned script with the factor log restricted to the remaining signs.

~~~sh
tail_dir="$replay_dir/wronskian-tail"
mkdir -p "$tail_dir"
cp quartic_mixed_wronskian.py quartic_mixed_masks.out "$tail_dir/"
rg '"system": 7, .*"sign": (399|564|783|911),' quartic_mixed_factor.out \
    > "$tail_dir/quartic_mixed_factor.out"
PYTHONPATH="$PWD" nice -n 19 timeout 600 "$PYTHON" -B \
    "$tail_dir/quartic_mixed_wronskian.py" --singular "$SINGULAR"
~~~

The replay scope includes the exclusion certificates for (a)–(f). The unrestricted quartic attempts that stopped during Wronskian construction and the four-branch quintic attempts that reached the per-case Gröbner limit were inspected as recorded attempts. The replay uses the completed contact calculation for the quartic anomaly claim and the harmonic-quartet proof for the rational quintic exclusion.

For the independent scripts, run from the same directory with `review_dir` resolved to an absolute path.

~~~sh
nice -n 19 timeout 120 "$PYTHON" -B "$review_dir/conic_ideals.py" \
    root_conic_contacts.out --singular "$SINGULAR"
nice -n 19 timeout 150 "$PYTHON" -B "$review_dir/quartic_restrictions.py" .
nice -n 19 timeout 90 sage -python -B "$review_dir/elliptic_quartics.py"
nice -n 19 timeout 240 "$PYTHON" -B "$review_dir/profile_base_checks.py" \
    ../effective --singular "$SINGULAR"
~~~

The independent conic ideal check took 4.8 s and excluded all 21 systems. The line-restriction and family-overlap check took 70.3 s including a 42 s wait for a compute slot. It checked the five all-square quartics, the 29, 21 and 26 tabulated forms and both families. The Sage function-field check took 5.6 s and returned genus one for each of the three elliptic all-square quartics. For the third quartic, the chart $r=1$ gives $z^2=(t^2-2)/(t^2-1)$, so $z(t^2-1)$ satisfies the squarefree quartic model used in the check. The models for $J_0$ and $J_1$ follow from the substitutions in Part 5, followed by clearing the square denominators. [Part 5, §3][p5]

I checked Auel–Singer's Remark A.2 for the scope of their conic list. Their question concerns all conics in the embedding, as does (b). The cited rational-curve classification by Carlson concerns the broader problem on the resolution. [Auel–Singer](https://arxiv.org/abs/2609.09351) · [Carlson](https://aixiv.online/abs/2612.00004)

## Statements for Lean

- Enumerate the 20 cell-line crossings, the 53 masks and the disjoint covers of the grid by three triples. The two covers are the row and column partitions.
- Formalize the harmonic deletion obstruction as the three cross-ratio evaluations for the other four-subsets of $\{\infty,0,1,-1,2\}$ over a characteristic-zero field.
- Check the square restrictions of the five representatives as polynomial identities and the projections of the two even families to conics. Their completeness via exact saturation and geometric irreducibility still uses external algebra.

## Next

1. For the seven- and eight-square searches, restore the cell labels of each plane candidate under board symmetry, then compute the odd valuations on each normalization branch and the rank of the geometric Kummer classes for the retained cells.
2. For the genus-one classification on $X_9$, start from the remaining 157 quartic and 30 quintic four-branch systems in Part 6. [Part 6, §2][p6]

[p3]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/PART3.md
[p4]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/PART4.md
[p5]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/PART5.md
[p6]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/PART6.md
[prior]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/reviews/prior-squares/REVIEW.md
[reconstruct]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/quartic_linear_verify.py
[centre]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/quartic_reconstruct_4.out
[centregenera]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/quartic_omit_checks_4.out
[gluing]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/quartic_linear_gluing.py
[quarticchecks]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/quartic_root_checks.out
[conicenum]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/root_conic_contacts.py
[cubic]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/root_cubic_contacts.out
[cubicideals]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/root_cubic_elimination.out
[masks]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/root_branch_masks.out
[threeload]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/root_quartic_three_branches.out
[mixedrank]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/squares/exceptional/quartic_mixed_wronskian.out
