# Referee report on the imported seven-square pencils

| Item | Verdict | What may be cited |
|---|---|---|
| A2 · Lines through the Bremner–Sallows board | **Confirmed.** · `written proof, independently refereed` | For the six original noncentral square cells the geometric lift keeping the centre has genus \(1+2^{r-2}(r-3)\). The exceptional directions have ranks 4 and 5 in counts 4 and 9. On every line through the seed the seven-square lift has genus at least five. The sharp maxima of six selected cells in genus one and five in genus zero also hold for arbitrary selections on this pencil. |
| A3 · Fourteen six-cell recipes | **Confirmed.** · `computer algebra / numerics only` for the finite experiment | The split cubic gives the square tests via 2-descent. There are 14 recipes with the centre retained and one of the six noncentral seed squares omitted. For the ten recipes with varying \(D/m\), the trials \(3P,5P,7P,9P,11P\) yield 46 dihedral orbits outside the seed orbit, with positive pairwise-distinct entries and exactly six square entries per board. |
| A4 · Five tangencies and the four-tangent seed conics | **Confirmed.** · `written proof, independently refereed` | The 18 smooth conics with at least five tangencies form four board orbits and admit no rational nine-square point, including points where a cell vanishes. The 28 smooth conics over \(\mathbf Q\) through the seed with four cell-line tangencies are distinct. Their lifts keeping the seven seed squares have genus five. |
| A5 · Value pencils | **Confirmed with a projective chart clarification.** · `written proof, independently refereed` | Turn and Mixed admit no nine-square point by exact projective residue tests at 23 and 29. Mixed admits at most seven squares after any nonzero rational scale. Flip has no nine-square point by its fixed nonsquare in the affine chart and the centre-zero condition at infinity. |
| A7 · Quartic-field control | **Confirmed.** · `computer algebra / numerics only` | The board \((425:104:304)\) has 5, 8 and 9 square entries over \(\mathbf Q\), \(\mathbf Q(\sqrt{17})\) and \(\mathbf Q(\sqrt{17},\sqrt{321})\), respectively. |
| A8 · Two-seed experiments | **Confirmed for the replayed line experiment.** · `computer algebra / numerics only` | The catalogue has \(46+52\) distinct six-square orbits before adding Bremner's board. The 36 chosen seed alignments yield 1,440 line-lift trials and 1,135 positive distinct four-square outputs, as specified by the test. |
| A9 · Nine squares on seven lines | **Confirmed with a scope correction.** · `written proof, independently refereed` | The seven sums agree identically and the eighth is equivalent to \(L+H=2M\). Positive rank of \(E_{210}\) supplies infinitely many seven-line examples with distinct entries. The identities impose no universal obstruction to the eighth sum. |

This review refers to commit `04939e676e8573c248727909fa41b16fe63a53fc`. Item A8 is the two-seed catalogue in that revision, and A9 is the elliptic seven-line construction. The imported scripts ran from a separate export. [Prior inventory](../../prior/squares/REPORT.md)

## Defects

- **A5 omits the point at infinity in the written Flip proof.** The fixed nonsquare 360721 and the square centre apply with \(m=180625\). The remaining point of Flip is \((0:1:1)\). Its opposite corners with values \(m+S\) and \(m-S\) have different signs after any nonzero rational scale. This closes the projective statement. [Value pencils](../../prior/squares/value-pencils.md#all-height-exclusion-on-the-three-pencils)
- **A9's summary overstates the seven-line result.** The inventory's dead-end bullet says the eighth line “never” holds. The available proof gives the equation \(L+H=2M\), and the cited additional exclusion note is absent from the import. Even on \(E_{210}\) the unrestricted statement with repeated entries is false, since taking \(L=M=H=841/4\) gives the eighth sum as well. A distinct-entry obstruction requires its own hypotheses and proof. [Prior inventory](../../prior/squares/REPORT.md#2e-dead-ends-each-with-its-reason) · [Elliptic construction](../../prior/squares/axis-cosets.md#why-the-cube-lift-fails-and-the-square-lift-works)
- **The A8 tally covers the joins of catalogue boards.** The imported double-seed note and program give the line parameters and specified group computations for the 1,135 outputs. The two-seed conic claim in the inventory has no experiment range or evidence in the cited import. [Double-seed note](../../prior/squares/six-square-catalogue.md)

## Uncertain concerns

The fixed-corner exclusion cited when the four recipes on \(D/m=5544/7225\) are set aside is in a note outside this import. The count of four such recipes and the computations for the ten remaining recipes are checked. The cited fixed-corner exclusion has not been used to claim an all-height result on those four.

## Optional suggestions

- Name the curve over the value line and the split cubic separately when citing A3. The displayed square-root multiplication is a degree-four map to the cubic, and its image over \(\mathbf Q\) is described by the square classes at the seed.
- Cite the geometric line bound and the finite nonincidence at Bremner's point for the general seven-cell lower bound. Keep the 13 explicit directions and the 14 recipes for the exact structure of the original-cell pencil.

## Mathematical audit

### A2 · Geometry and the general line theorem

Normalize on \(m=180625\). The centre is a fixed square, so the cover for the seven selected cells adjoins the square roots of the six noncentral forms. A constant is a square because it equals its value at the seed. Two nonconstant forms with a common zero have the same normalized slope and their quotient is a square constant. The remaining \(r\) distinct finite zeros give independent Kummer classes by their odd valuations. Infinity also ramifies because each surviving affine form has odd pole order. There are \(r+1\) branches and the cover has degree \(2^r\); Hurwitz gives \(1+2^{r-2}(r-3)\). The analogous projective description uses the \(r+1\) distinct intersections with the seven cell lines, including the centre line at infinity. [Pencil branch count](../../prior/squares/lines-through-bremner.md#branch-point-count) · [Reviewed Kummer line criterion](../low-degree/REPORT.md)

The possible decreases in the branch count occur exactly in directions to crossings of two of the selected cell lines. An independent incidence enumeration of all pairwise intersections gives four directions of rank 4, nine of rank 5 and rank 6 elsewhere. The primitive affine directions of rank 4, in \((S,D)\), are \((1,0),(1,-1),(41496,42025),(139129,138600)\). The last two meet \((1:0:1)\) and \((1:-1:0)\). For the six-square example take the three kept cells at either triple, the centre and two of the remaining three kept cells. The intersections then number four. Taking only one of those other cells gives three intersections and a five-square genus-zero lift. [Independent pencil check](audit_pencil.py)

The general line geometry gives the lower bound for arbitrary cell selections after a separate finite check. All 69 joins of two full-arrangement crossings miss \(P_0\). Thus any line through \(P_0\) can meet at most one arrangement crossing. At most three kept lines meet there, so \(k\) selected cells give at least \(k-2\) distinct intersections for any selection. With seven this gives genus at least five, and with six it excludes genus zero. The same bound shows at most six selected cells for genus one. The exact distribution of the 13 directions uses the contact groups of the original seven cells. [Reviewed general line geometry](../surfaces-invariants/REPORT.md) · [Independent pencil check](audit_pencil.py)

### A3 · Group model and finite outputs

For representatives \(c_i+k_it\) with distinct zeros and \(k_i\ne0\), put \(K=k_1 k_2 k_3\). Then \(X=Kt\), \(Y=K\prod_i\sqrt{c_i+k_it}\) give the displayed cubic, because its three linear factors are \((K/k_i)(c_i+k_it)\). The three distinct rational roots give full rational 2-torsion. On the nonexceptional points of a split cubic, the three factor square classes are the Kummer map for \(E(\mathbf Q)/2E(\mathbf Q)\). An odd multiple of the seed has the same classes. Dividing by the fixed factors \(K/k_i\) shows that the three \(c_i+k_it\) are again squares. Proportionality and the square constants recover the other retained cells. [Pencil group arithmetic](../../prior/squares/lines-through-bremner.md#group-arithmetic)

The source recipe pass reproduced the 14 pairs of direction and omitted cell. The independent computation constructs the recipes from projective contact groups, works in short Weierstrass coordinates \(X'=9X+3a\), \(Y'=27Y\) for a cubic with \(X^2\) coefficient \(a\), and computes the odd multiples by binary addition. The checks \(2P,4P,6P,8P\ne O\) certify infinite order by Mazur's list for full rational 2-torsion. The outputs were compared by the sorted absolute normalized offsets, which identify a dihedral orbit. The 46 retained outputs are distinct in that sense. This is a finite test of the chosen multiples, with no bound on other multiples. [Independent pencil check](audit_pencil.py) · [Source replay](../../prior/squares/scripts/bremner_pencil.py)

### A4 · Tangency and incidence

The 18-conic classification is also the five-tangency case in the reviewed low-degree census. Five cell-line tangencies mean that the dual conic contains five grid points. Among the eight grid triples there are 22 intersecting pairs, and the union of any three triples has at least six cells. Inclusion–exclusion gives \(8\binom62-22=98\) five-sets containing a triple. The remaining 28 determine unique smooth dual conics. The four orbit sizes are 8, 2, 4 and 4. The orbit of size two consists of \(3m^2=4(S^2\pm SD+D^2)\), the six-tangent conics. The repeated choices of five tangencies give \(8+2\binom65+4+4=28\). [Reviewed conic sample](../low-degree/REPORT.md#independent-exact-pattern-sample) · [Imported tangent proof](../../prior/squares/tangent-conics.md#five-or-more-tangencies)

For the nine-square exclusion, on the normalization a tangent cell has the form of a common homogeneous scale times a constant times a square. Thus the ratio between two nonvanishing tangent values has their fixed class ratio. A point on a smooth conic can lie on at most one of its specified tangent lines, since every such line meets the conic only at its contact point. In each of the four orbits the class multiplicities leave two distinct classes after deleting any one tangent. This covers the points at the contacts as well as the open where all cells are nonzero. On that open one can also apply the arithmetic part of the seven-cell conic theorem to any seven-cell set containing five tangents. [Tangent classes](../../prior/squares/tangent-conics.md#five-or-more-tangencies) · [Independent tangency check](audit_tangencies.py)

For four tangencies through \(P_0\), choose the first three dual points as a basis and rescale their representatives so that their sum is the fourth. In the resulting coordinates a dual conic has zero diagonal and off-diagonal entries \(\alpha,\beta,\gamma=-\alpha-\beta\). The primal point has coordinates \(p,q,r\) obtained by evaluation on that rescaled dual basis. The equation from the adjugate is

\[
-(p+r)^2\alpha^2+2\big(qr-p(p+q+r)\big)\alpha\beta-(p+q)^2\beta^2=0.
\]

Its discriminant is \(-16pqr(p+q+r)\). The three singular directions set one of \(\alpha,\beta,\gamma\) to zero. Substitution gives, up to scale, the negatives of the squares \((p+q)^2,(p+r)^2,(q+r)^2\). The finite check verifies that these and the discriminants are nonzero on all 78 four-sets in general position. Fourteen discriminants are squares in \(\mathbf Q\). The 28 projective roots give distinct smooth conics, each with exactly four tangencies, all in the kept seven-cell set. On every conic, the other three selected lines are secants and no two of them share an intersection on the conic. There are six odd places. The three secant ratios to a tangent are independent because they have disjoint odd support. Hurwitz gives genus five. The reviewed general conic classification supplies the weaker exclusion of genus at most one through this rational seven-square board. [Four-tangency proof](../../prior/squares/tangent-conics.md#four-tangencies-through-bremner) · [Independent tangency check](audit_tangencies.py)

Keeping two of the three secants gives \(r=2,B=4\), hence genus one. At the seed all four tangent ratios to any chosen tangent are rational squares, so those ratios remain squares in the conic's function field. The first residual square gives a pointed conic and the second gives a quartic in its parameter. Matching the square root to order two uses the rational Taylor coefficients at the seed, which are defined because the seed evaluations are nonzero. This gives a factor of degree at most one after removing the triple zero. The algorithm tests the residual root once for each ordering of the chosen pair. All the steps were defined in the source run, which obtained 52 distinct positive six-square orbits in 144 trials. This last result is `computer algebra / numerics only`. [Imported lifting method](../../prior/squares/tangent-conics.md#one-exact-lift-per-ordering) · [Source script](../../prior/squares/scripts/tangent_conic.py)

### A5 · Arithmetic on the value pencils

Clear a shared denominator so that each pencil is represented by integral homogeneous linear forms \(L_i(u,v)\). If the selected entries are squares after a rational scale, every \(L_iL_j\) in the selected set is a rational square and an integer, hence an integer square. For finite \(u/v\) the common scale cancels from the products by a square factor. For \(v=0\) use the homogeneous values directly. A primitive integral parameter pair reduces to a projective point at each prime, and choosing a different unit representative multiplies the products by a square, so both residue charts are required.

In \(\mathbf F_p\) all selected nonzero residues must have the same quadratic character, and zero residues can always be included in this necessary product test. The independent test counts zeros and the two character classes, without searching through cell subsets. Turn modulo 23 gives maxima \(5,6,7,8\) in counts \(11,8,3,2\). Mixed modulo 29 gives \(5,6,7\) in counts \(14,11,5\). These maxima bound rational square selections and make no existence claim at the residues attaining them. On the affine Flip pencil slot 3 remains 360721, strictly between \(600^2\) and \(601^2\). The square centre forces any scale for a full lift to be a square. The projective point at infinity is covered by the centre-zero argument above. [Value pencils](../../prior/squares/value-pencils.md#all-height-exclusion-on-the-three-pencils) · [Independent residue check](audit_pencil.py)

### A7–A9 · Controls and scope

The quartic-field control has square-class multiset \(1\) five times, \(17\) three times and \(321\) once. In particular \(833=17\cdot7^2\). The two latter classes are independent, so the field for all nine at the same scale has degree four. It also has minimal degree four if common rescaling is allowed, since the ratios to any of the five original rational squares still require both classes. The exact replay checks positivity, distinctness and the eight line sums. [Control board](../../prior/squares/manuscript-quartic-field-control.tex) · [Example checks](../../prior/squares/scripts/check_examples.py)

The two-seed line comparison regenerated its 98 catalogue orbits and 38,024 relative alignments. Of these, 8,377 have fewer than three common noncentral squares and 448 more lie on excluded lines. The remaining signatures have equal numbers of common noncentral squares and distinct nonzero factors, with counts 17,552, 10,491 and 1,156 for three, four and five respectively. The two rational endpoint points on each split cubic have the same Kummer character because all three selected cells are squares at both ends. Adding or subtracting an even multiple preserves that character. The 1,440 specified group trials reproduce 305 rejected nonpositive outputs and 1,135 four-square orbits. This is a finite statement about the generating choices and the exclusion filters. [Two-seed experiment](../../prior/squares/six-square-catalogue.md)

For A9 a finite doubled point on \(y^2=x(x^2-c^2)\) has

\[
x(2P)=\left(\frac{x^2+c^2}{2y}\right)^2,\qquad
x(2P)\pm c=\left(\frac{x^2\pm2cx-c^2}{2y}\right)^2.
\]

The displayed grid has all row and column sums and its first diagonal equal to \(L+M+H\). The other diagonal sums to \(3M\). On \(E_{210}\), \(P=(490,9800)\) is rational and \(x(2P)=841/4\) is nonintegral, proving infinite order by Nagell–Lutz on the integral short model. The abscissae of the even multiples are infinite. Choose the three middles from that set, avoiding the finitely many equalities at distance \(0,c,2c\) and the equality \(L+H=2M\). This gives infinitely many boards with nine distinct square entries and exactly the seven displayed equal lines. [Seven-line identities](../../prior/squares/axis-cosets.md#why-the-cube-lift-fails-and-the-square-lift-works) · [Independent rank witness](audit_pencil.py)

## Finite checks and written arguments

The middle column records the scope attributed to Lean in the imported notes. The old modules and build logs are absent from this import. The exact replays substantiate the finite results below without assigning them a Lean status in this repository.

| Item | Earlier finite or algebraic certificates reported in the import | Written step and scope |
|---|---|---|
| A2 | Seed normalization and all zeros and mergers of the six slopes, including the vertical direction. | Independence, ramification and Hurwitz give the genus. The broader assertion for arbitrary selected cells also uses the finite nonincidence with the 69 joins. Both arguments are complete. |
| A3 | The cubic substitution and one displayed (3P) calculation with the recovered grid. | Split 2-descent proves the preservation of the specified squares. Infinite order of the ten tested seeds follows from the exact group calculations and Mazur's theorem. The 46-grid tally is a bounded replay. |
| A4 | Candidate coverage and nonsingularity for five tangencies, the class conflicts, the four-tangency discriminant and count, and a displayed six-square control. | Duality and Bézout justify the search spaces. Kummer classes and Hurwitz give the genera after testing the contacts. The class argument applies also at vanishing cells by the contact check above. The 52-grid tally is bounded by the stated quartic-step recipe. |
| A5 | Coefficient arrays, projective residue charts, the scaled-square implication, the fixed-cell obstruction and a five-square Flip example. The exact replay supplies the stronger Mixed maximum of seven. | The modular certificate applies at every rational parameter by primitive reduction. The written Flip proof is complete with the additional infinity case. |
| A7 | The displayed board and its square tests. | The square-class description gives both the field tower and its minimality. |
| A8 | The root-merger criterion, the cubic identity and the specified mixed-lift control. | Split 2-descent justifies the four group combinations. The alignment and output totals are for the finite line experiment. |
| A9 | The polynomial identities for the seven sums and the eighth-line condition. | Duplication, the exact non-torsion witness and the avoidance of finitely many equalities give infinitely many seven-line boards. This proves the presented construction in that scope. |

## Reproduction

All runs used exact arithmetic. The source scripts use integers, rationals and exact elliptic group operations through PARI/GP where called. The independent pencil script uses Python rational arithmetic and its own short Weierstrass group law. The tangency script uses rational SymPy matrices. There are no random samples.

From the repository root, set `review_copy` to an empty scratch directory outside the checkout, and `review_python` to the absolute path of the project Python. Export the pinned source before running the imported scripts. The source commands in the table are relative to the exported `prior/squares/scripts` directory. Run them sequentially with one thread and a timeout. Use the local compute limiter for the batch or for the double-seed command.

```bash
review_python="$PWD/.venv/bin/python"
git archive 04939e676e8573c248727909fa41b16fe63a53fc prior/squares |
  tar -x -C "$review_copy"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$review_copy/prior/squares/scripts"
```

| Imported command after `"$review_python" -B` | Wall time | Replay result |
|---|---:|---|
| `bremner_pencil.py` | 0.101 s | 13 exceptional directions and 14 recipes. Ten infinite-order seeds. The tested odd multiples give 46 retained six-square boards and four nonpositive outputs. |
| `tangent_conic.py explore` | 4.356 s | 18 conics with at least five tangencies and 28 four-tangent conics through the seed, all with seven-cell genus five. The 72 residual covers yield 144 ordered trials, with 40 nonpositive, 52 duplicate and 52 retained. |
| `value_pencil.py local Turn` | 0.871 s | The projective threshold at 23 agrees with the printed histogram. |
| `value_pencil.py local Mixed` | 0.819 s | The projective threshold at 29 agrees with the printed histogram. |
| `value_pencil.py elliptic Flip` | 0.178 s | Four tested models, 28 five-square outputs and 28 repeated scales. The displayed control agrees. |
| `check_examples.py` | 0.038 s | The seed and the quartic-field control agree. |
| `double_seed.py lift` | 20.173 s | The catalogue, alignment census, lift results and printed control agree. |

The independent commands below are relative to the repository root. The pencil audit reproduced the nonincidence, the 13 directions, the 14 recipes, the 46 boards, both residue histograms and the \(E_{210}\) witness. The same run independently found all 18 five-tangency conics in four orbits and verified that their class conflicts survive at every contact. That combined attempt took 31.094 s including about 30 s of queue time. It stopped in the four-tangency audit on a matrix API error, corrected in the script below. A local retry reached a slot after 29 min 39 s and exited before Python because the standalone timing command was unavailable. I cancelled a second retry after five minutes in a saturated queue. The four-tangency and genus checks for the 28 conics therefore rely on the completed source replay and the reviewed argument. The group operations in the tangent and two-seed output experiments were replayed with the source programs.

```bash
.venv/bin/python -B reviews/prior-seven/audit_pencil.py
.venv/bin/python -B reviews/prior-seven/audit_tangencies.py
```

## Statements for Lean

- Enumerate the cell-line contact groups through the integral seed, proving that there are four directions of rank four and nine of rank five for the original seven cells, and that the seed misses each join of two arrangement crossings.
- Port the discriminant identity and enumerate the nonsingular roots for the four-tangent conics through the seed. For each of the 28 conics, test the three residual pairs for a shared contact. For the 18 conics with at least five tangencies, prove the existence of conflicting tangent classes after any one tangent is removed.
- Port the quadratic-character counts on the two projective residue charts, including the seven-slot Mixed bound. For Flip add the elementary centre-zero case. The A9 duplication and seven-sum identities are also direct rational identities.

## Next

1. Add the infinity case to the Flip proof and use the exact line-experiment scope for the A8 tally.
2. Replace the universal eighth-line exclusion in the A9 summary by its stated equation. Cite any stronger exclusion only with the hypotheses of its construction and the corresponding proof.
