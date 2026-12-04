**Nothing in this paper has been refereed by a human.** All checks below were made by AI systems, which can share blind spots even when they belong to different model families. Section 10 of the paper lists the checks statement by statement.

- **Underlying reports.** Each was refereed by an independent AI system of a different model family, which re-derived the arguments and recomputed the computations with its own code. The referee reports and their scripts are in the repository under `reviews/`.
- **Eight-line double planes and the value 426.** The three transcendental ranks were determined twice, by different routes and by systems of different model families. Both determinations share the eigen-decomposition and the six-line Picard numbers; they are not two independent proofs of 426 from scratch.
- **The text of the paper.** Two AI referee readings (`reviews/picard-paper/REPORT.md`, fourteen corrections; `SECOND-READ.md`, four corrections), all corrections applied, and a third reading limited to the passages changed by the last four (`THIRD-READ.md`). A citation audit compared attributions, quotations and statement numbers with the sources (`literature/PREPRINT-CITATION-AUDIT.md`, seventeen corrections, all applied).
- **Recomputation.** `papers/picard-numbers/tables.py` (a few seconds) recomputes the combinatorial tables; `papers/picard-numbers/certificates.py` (under a minute) recomputes the point counts, Frobenius polynomials, fibre types and polynomial identities. All arithmetic is exact, and each script stops with an `AssertionError` if a value differs from the expected one. The scripts check selected inputs and expected outputs; they do not compare their results with the typeset prose.
- **Lean 4.** Only the combinatorial bookkeeping is formalised (`MagicSquareCurves/Picard.lean`). The Picard numbers are derived there from three named hypotheses that are stated but not proved in Lean: the additivity formula, the sixteen Picard numbers of the six-line double planes and the three transcendental ranks of the eight-line double planes. No statement about cohomology, Picard groups or Frobenius is formalised.
- **The posted matrix of Auel and Singer.** Its rank 518 and inertia (63, 455), and rank 424 with inertia (1, 423) after the local corrections, are exact computations on the stored intersection data of that paper's code repository; the intersections themselves were not recomputed.

To reproduce, from the repository root at the tag `picard-preprint-aixiv-1`, with Python 3 and the packages `sympy` and `numpy`:

```sh
python papers/picard-numbers/tables.py
python papers/picard-numbers/certificates.py
```
