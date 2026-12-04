# The Picard Numbers of Magic Square Surfaces

Preprint by Kacper Bąk (version of 4 December 2026). Source: `main.tex`; compiled: `main.pdf` (36 pages).
Posted as [aiXiv:2612.01669](https://aixiv.online/abs/2612.01669), version 1, received 2026-12-04 09:02:48 UTC.
The state of the repository corresponding to this version is tagged `picard-preprint-aixiv-1`. The PDF on aiXiv is
`main.pdf` at that tag, and the source archive there (SHA-256
`d584681695a4e6370bb123db811954e22b08e2be9cd1920aabacead34a6690cf`, the content hash of the aiXiv record) holds
`main.tex`, `refs.bib` and `generated/` as they are at that tag.

## What the paper is

A 3×3 magic square is `m + iS + jD`, `(i, j) ∈ {−1, 0, 1}²`. Requiring a set `A` of its nine entries to be squares
defines a surface `X_A`, a `(Z/2)^(|A|−1)`-cover of the plane branched along `|A|` lines. The paper determines the
geometric Picard number of the minimal resolution of `X_A` for every configuration of six to nine cells, in
characteristic zero:

| surfaces | Picard numbers |
|---|---|
| the six-line double planes and six-square K3 surfaces of the sixteen configurations `6a`…`6p` | 20 (six types), 19 (seven types), 18 (three types) |
| the eight seven-square surfaces (`7a`…`7h`) | 60, 57, 61, 56, 56, 58, 54, 54 |
| the three eight-line double planes | 35, 34, 36 (transcendental ranks 9, 10, 8) |
| the three eight-square surfaces (`8a`, `8b`, `8c`) | 164, 157, 150 |
| the surface of magic squares of nine squares | 426 (with `b₂ = 766`) |

It also determines the Galois representation on the Néron–Severi group of the seven-, eight- and nine-square
surfaces: splitting fields `Q(ζ₈)` (`7a`), `Q(ζ₁₂)` (`7f`), `Q(ζ₂₄)` (all others); ranks of the Picard group over `Q`
33, 32, 32, 32, 30, 36, 31, 30 for `7a`…`7h`, 86, 86, 82 for `8a`, `8b`, `8c` and 222 for the nine-square surface.
Consequently every geometrically irreducible curve of negative self-intersection on these surfaces is defined over
`Q(ζ₂₄)`. Finally it compares the value 426 with the published bound `518 ≤ ρ ≤ 544` of Auel and Singer (arXiv:2609.09351v1, Theorem 3).
The values for the sixteen K3 surfaces are not new (Auel–Singer, Table 2, who also report a computation by Testa
and Várilly-Alvarado); the paper gives an independent proof.

## Status

**Preprint. The mathematics was produced by AI systems under the author's direction and cross-checked by independent
AI systems of different model families; nothing in it has been refereed by a human.**

- The underlying reports were each refereed by an independent AI system (table below).
- The text of the paper had two AI referee readings and a third reading limited to the last corrections; the
  reports are in `reviews/picard-paper/` (`REPORT.md`, `SECOND-READ.md` and `THIRD-READ.md`). The first read, by an
  independent AI system of another model family, confirmed Theorems A to D as stated and corrected the hypothesis
  of Theorem E(iv) (the component must dominate the plane curve); its fourteen corrections were all applied. The
  second read checked the proof of Theorem E(v), reproduced Table 11 and verified the split-curve restriction in
  Lemma 4.10(b) and the twist in Lemma 6.5; its four corrections were then applied. The third read, limited to the
  passages changed by those four and made by a separate AI system of the same model family as the first two reads,
  confirmed all four and asked for one further change, which was made: the words "geometrically irreducible" in the
  abstract.
- Theorem E(v) (eight and nine cells) is a new statement added after the first read, not a correction.
- A further AI system, independent of those that wrote and refereed the reports, examined the first draft: it
  separately checked the enumeration behind Table 11 and identified the two corrections to the lemmas (the scope of
  Lemma 4.10(b); the quadratic twist by −1 in Lemma 6.5).
- The citations were audited against the sources (`literature/PREPRINT-CITATION-AUDIT.md`): seventeen corrections,
  all applied in this version.
- Only the combinatorial bookkeeping is formalised in Lean (`MagicSquareCurves/Picard.lean`): the Picard numbers
  are derived there from three named hypotheses (the additivity formula and the Picard numbers of the six-line and
  eight-line double planes), which are not formalised.

Section 10 of the paper ("Provenance and verification") says exactly which checks exist for which statement.

## Files

| file | content |
|---|---|
| `main.tex`, `refs.bib` | source (class `amsart`, standard packages) |
| `main.pdf` | compiled paper |
| `tables.py` | recomputes the combinatorial tables from `surfaces/invariants/configurations.json`: configurations, invariants, dimensions of the eigen-pieces, types of all six- and eight-element subsets, split lines of the sixteen six-line types, Picard numbers (from the stated Picard numbers of the double planes), Galois characters for seven, eight and nine cells. Writes eight fragments `generated/tab-*.tex` and `tables.json`. |
| `certificates.py` | recomputes the point counts of Tables 5 and 7 (character sums over `P²(F_q)`, Weierstrass sums of the elliptic quotients), the Frobenius polynomials, their cyclotomic parts and discriminant square classes, the singular fibres over `Q` and modulo the primes used (Table 6), the polynomial identities of Section 6 and the sign of the twist in Lemma 6.5. Writes three fragments `generated/tab-*.tex` and `certificates.json`. |
| `posted_matrix.py` | exact rank and inertia of the intersection matrix posted with arXiv:2609.09351v1, before and after the local corrections of Section 9. It reprocesses the stored intersection data of that paper's code repository (two files, not copied here); it does not recompute the intersections. |
| `generated/` | LaTeX fragments of the tables, read by `main.tex` |
| `aixiv.json`, `aixiv/` | metadata for posting the paper on aiXiv (https://aixiv.online): category, licence, the AI-use declaration with the models used, and the process, harness, verification and negative-results notes shown next to the paper there. The abstract in `aixiv/abstract.txt` is the abstract of the paper with its macros expanded. |

The assertions in `tables.py` and `certificates.py` check selected inputs and the expected outputs; they do not
compare their results with the typeset prose. The numerical experiment mentioned in Remark 6.8 has its own script
(`nine/picard/numerics/`).

## How to reproduce

From the repository root, with the repository's Python environment (sympy, numpy, python-flint):

```sh
.venv/bin/python papers/picard-numbers/tables.py          # about 3 s
.venv/bin/python papers/picard-numbers/certificates.py    # about 40 s
.venv/bin/python papers/picard-numbers/posted_matrix.py DIRECTORY   # about 1 min; DIRECTORY holds Comps.m and IntersectionMatrix.m
```

All arithmetic is exact. Each script stops with an `AssertionError` if a value differs from the expected one. The
expected output of `posted_matrix.py` is: posted matrix rank 518, inertia (63, 455); corrected matrix rank 424,
inertia (1, 423).

To compile the paper (from this folder):

```sh
tectonic main.tex        # or: pdflatex main && bibtex main && pdflatex main && pdflatex main
```

## Where the underlying reports and certificates are

| statement | report | independent referee report |
|---|---|---|
| singularities, resolution, invariants | `surfaces/invariants/REPORT.md` | `reviews/surfaces-invariants/REPORT.md` |
| eigen-decomposition, additivity of the Picard number, the posted matrix | `surfaces/picard/REPORT.md` | `reviews/picard-conflict/REPORT.md` |
| six-line double planes; seven-square surfaces | `surfaces/picard/REPORT.md` | `reviews/picard-k3/REPORT.md` |
| eight-line transcendental ranks (two independent determinations, sharing the decomposition and the six-line values); `ρ = 426`; eight-square surfaces | `nine/picard/REPORT.md` and, by another route, `surfaces/picard/NINE.md` | `reviews/nine-picard/REPORT.md`; numerical experiment in `nine/picard/numerics/` |
| Galois action for seven squares | `exotic/second/REPORT.md` | `reviews/ns-field/REPORT.md` |
| Galois action for eight and nine squares | `exotic/second/PART3.md`, Section 3 | `reviews/picard-paper/SECOND-READ.md` (proof of Theorem E(v) checked, Table 11 recomputed); enumeration also repeated by `tables.py` and by a further AI system, independent of those that wrote and refereed the reports |
| explicit curves spanning `NS ⊗ Q` on the seven-square surfaces | `surfaces/picard/REPORT.md`, sections L and G | `reviews/picard-generators/REPORT.md` |
| the text of the paper | `papers/picard-numbers/main.tex` | `reviews/picard-paper/REPORT.md`, `reviews/picard-paper/SECOND-READ.md`, `reviews/picard-paper/THIRD-READ.md` (the last corrections only) |
| citations | — | `literature/PREPRINT-CITATION-AUDIT.md` |
| literature and novelty | `literature/NOVELTY.md`, `literature/PICARD-PRIOR-ART.md`, `literature/PICARD-REFS.bib` | — |
| Lean bookkeeping | `MagicSquareCurves/Picard.lean`, `MagicSquareCurves/INDEX.md` | — |
