This paper reports results of a research project on the surfaces $X_A$ of $3\times3$ magic squares with a prescribed set $A$ of square entries. The mathematical work was done by AI systems (large language models working as agents, with access to computer algebra systems and to the literature) under the direction of the author.

**How the results were produced.** Each result was first written up, with proofs and scripts, by one AI system in a report in the public repository. Each report was then examined by an independent AI system of a different model family, acting as a referee with the instruction to re-derive the arguments and to recompute the computations with its own code. Corrections found by the referees were applied before the statements were used. The text of the paper was written by an AI system from those reports; it was then itself submitted to AI referee readings and to a citation audit.

**The path to the result.**

1. Singularities, resolution and invariants of the surfaces (Section 2).
2. The decisive step: the eigen-decomposition of $H^2$ under the group of sign changes, with a description of the algebraic part of each piece, including the classes coming from the nodes (Section 3). It reduces the Picard number of every surface to those of double planes branched along six or eight of the lines: $\rho(\widetilde X_A)=b_2-\sum_{|T|=6}(22-\rho(\widetilde B_T))-\sum_{|T|=8}(44-\rho(\widetilde B_T))$.
3. The sixteen six-line double planes (K3 surfaces): lower bounds from explicit lines and a conic, upper bounds by reduction modulo primes with van Luijk's method (Section 5).
4. The three eight-line double planes: reflection quotients that are elliptic surfaces, singular fibres, and the unconditional bound by Frobenius eigenvalues (Section 6).
5. The Picard numbers of the seven-, eight- and nine-square surfaces follow (Section 7), and the same pieces give the Galois representation on the Néron–Severi groups (Section 8).
6. The value $426$ for nine squares contradicts the published bound $518\le\rho\le544$; Section 9 locates the discrepancy in the posted intersection matrix.

The table at the end of `papers/picard-numbers/README.md` in the repository maps each statement to its report and to its independent referee report.
