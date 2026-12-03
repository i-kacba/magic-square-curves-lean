# Citation audit of `papers/picard-numbers/main.tex`

Audited version: `main.tex` of 3 December 2026 (1914 lines, "Draft of 3 December 2026") with `refs.bib` (278 lines).
Line numbers refer to that `main.tex`. Sources: the texts held for the literature track (arXiv and journal PDFs,
scans read on page images), `PICARD-REFS.bib`, Crossref (3 Dec 2026), the GitHub API for the public issue. Scope:
bibliographic data, statement numbers, attributions, quotations and priority claims. The mathematics was not checked.

**Summary.** No citation points to a statement that does not exist. Every statement number checked is correct:
- Edixhoven 3.4, Maulik-Poonen 3.6, Milne 6.1, van Luijk 2.2 and 2.3;
- Auel-Singer Theorems 2 and 3, Proposition 4.8, Remark 4.9 and Table 2;
- Stoll-Testa Theorems 1.2 and 3.4, Section 7 and Question 7.5; Beauville Corollary 2; BTVA Theorem 1.5;
- Schütt-Shioda Corollary 6.13, Gusić-Tadić Theorem 1.1, FNWZ Remark 2.4.

The bibliographic data of all 29 `refs.bib` entries agree with the publishers' data. The corrections below are
attributions or wordings that say slightly more or less than the source. The two that matter most are 1 (the Sallows
attribution has no source among the works cited) and 4 (the novelty sentence of §1 is contradicted by §6.3 of the
paper itself).

## Numbered corrections

1. **Lines 116–117 and `refs.bib` (new entry).**
   - *Wrong:* "is also attributed to L. Sallows (see \cite{BoyerWeb})". The cited web pages credit the square to
     Bremner only. `SquaresOfSquares.htm` labels it "3×3 magic square with seven square entries by Andrew Bremner",
     and the "Latest research" page quotes "the 1 example that Dr Andrew Bremner found". Bremner 1999 cites Sallows only
     for a different square, the near-miss "(1) of Sallows".
   - *Source of the attribution:* C. Boyer, *A search for 3x3 magic squares having more than six square integers among
     their nine distinct integers*, draft v2, 16 September 2004, http://www.multimagie.com/Search.pdf, p. 2: "Lee
     Sallows and Andrew Bremner had separately and previously found the only known example having seven square
     integers, excluding its symmetries, rotations and k² multiples."
   - *Right text:* "…it was exhibited by Bremner \cite{Bremner1999}; Boyer \cite{Boyer2004} reports that L. Sallows
     had found it independently."
   - *New entry:* `@misc{Boyer2004, author={Boyer, Christian}, title={A search for $3\times3$ magic squares having more
     than six square integers among their nine distinct integers}, note={Draft v2, 16 September 2004,
     \url{http://www.multimagie.com/Search.pdf}}}`.

2. **`refs.bib`, `BoyerWeb`.** The note gives only `…/English/SquaresOfSquares.htm`. The statement used at lines
   126–127 ("No other example is known") is on the "Latest research" page, which speaks of "the only known
   example". Add its URL, `http://www.multimagie.com/English/SquaresOfSquaresSearch.htm`.

3. **Lines 323–324: Stoll-Testa, Question 7.5.**
   - *Wrong:* the paper says that whether the cuboid surface contains only finitely many curves of genus ≤ 1 "is open
     [Question 7.5]". The question asks something stronger and different, verbatim: "Question 7.5. Are all the curves
     of (geometric) genus at most 1 on S contained in G?" (G is their explicit finite set of curves.)
   - *Right text:* "Stoll and Testa ask whether all curves of geometric genus at most one on it belong to an
     explicit finite set \cite[Question~7.5]{StollTesta}; even finiteness is not known."
   - The second clause is our reading: we found no finiteness statement. Their Lemma 7.6 gives only C·E ≥ 6 for
     rational curves and C·E ≥ 2 for curves of genus 1.
   - Line 1902 ("compare [Question 7.5]") is fine.

4. **Lines 332–334: novelty sentence.**
   - *Wrong:* "among abelian covers of the plane branched along line arrangements we found Picard numbers in the
     literature only for the cuboid surface and for Fermat surfaces". The paper's own §6.3 (lines 1141–1168) lists
     Picard numbers of double planes branched along six lines: Hosono-Lian-Takagi-Yau, Hunt, van Geemen-Top,
     Auel-Singer Table 2 and Bremner §3. These are abelian covers branched along line arrangements.
   - *Missing citation:* Fermat surfaces are named without a reference.
   - *Right text:* "…among abelian covers of the plane branched along line arrangements that are not K3 surfaces,
     we found Picard numbers in the literature only for the surface of cuboids \cite{StollTesta,Beauville2014} and for
     Fermat surfaces \cite{Shioda1982}."
   - *Bibliography:* add T. Shioda, *On the Picard number of a Fermat surface*, J. Fac. Sci. Univ. Tokyo Sect. IA
     Math. 28 (1982), 725–734. This entry is **not verified** (see the unverified list); alternatively drop "and for
     Fermat surfaces".
   - The claim for Theorems B, C and D agrees with `NOVELTY.md` (rows 1a–1c: not found).

5. **Lines 1688–1691: the 1204 classes of Auel-Singer.**
   - *Wrong:* "the preimages of 384 lines on quartic del Pezzo surfaces and of 148 lines on cubic surfaces", with the
     construction placed in Section 5.
   - *What the source says* (Auel-Singer v1, p. 4, verbatim): "In Sections 3 and 4, we produce 1204 divisors on Ṽ_Q̄
     including the 256 exceptional divisors, 416 split hyperplane sections over several number fields, and 384 and 148
     preimages of lines on quartic del Pezzo surfaces and cubic surfaces (respectively)". In §4 they stress: "We
     emphasize that these 384 count divisor classes, not line-preimages."
   - *Right text:* "…from 1204 divisor classes constructed in Sections 3 and 4 of \cite{AuelSinger}: the 256
     exceptional curves, 416 components of split hyperplane sections, and 384 and 148 divisors obtained from
     preimages of lines on quartic del Pezzo surfaces and on cubic surfaces onto which V maps. The intersection
     matrix and its rank are in \cite[Section~5]{AuelSinger}."
   - The rule (eq:ASrule) and its three hypotheses (lines 1693–1697) match their §5 exactly.

6. **Lines 1732–1733: the comment in the public issue.**
   - *Wrong:* "A comment in the same issue localises the excess of positive eigenvalues in the rows of the preimages
     of lines on del Pezzo surfaces". The localisation in the comment is conditional, verbatim: "The discrepancy is
     confined to the 532 preimages of lines. […] If that ordering is the 384 del Pezzo preimages followed by the 148
     cubic ones, this points at the del Pezzo side".
   - *Missing credit:* the comment also exhibits a 6 × 6 minor (`Comps[452..457]`, self-intersection −16) spanning a
     positive definite plane.
   - *Right text:* "A comment in the same issue localises the excess of positive eigenvalues to the 532 preimages of
     lines and, assuming the posted ordering, to those on quartic del Pezzo surfaces; it also exhibits six of these
     curves whose Gram matrix spans a positive definite plane."
   - The issue metadata in `refs.bib` (`SingerIssue`) is correct: title "IntersectionMatrix.m has 63 positive
     eigenvalues", user JorisT78, opened 2026-10-01T20:47:34Z, still open with one comment on 2026-12-03, stable URL
     as given.
   - The statement "first observed publicly" (lines 260, 1728) matches `NOVELTY.md` §1, where the issue is the
     earliest public record found. Safer: "to our knowledge first".

7. **Lines 176 and 1149: Testa and Várilly-Alvarado.**
   - *Issue:* "unpublished" goes beyond the source. Auel-Singer, Remark 4.9, verbatim: "Through personal
     communication, the authors were made aware that Damiano Testa and Tony Várilly-Alvarado had independently
     computed the geometric Picard ranks of all the magic octic K3 surfaces in 2014 using the same method of van Luijk."
   - *Right text, line 176:* "(\cite[Remark~4.9]{AuelSinger}; we found no publication of this computation)".
   - *Right text, line 1149:* "we found no publication of that work and know it only through this remark".

8. **Lines 1166–1167.**
   - *Wrong:* "We have not found the sixteen arrangements of this paper […] treated elsewhere, apart from
     \cite{AuelSinger}". Bremner \cite{Bremner2001} treats all sixteen configurations, as the surfaces X_T
     (intersections of three quadrics in P⁵; §§1–3). Auel-Singer number their orbits after his ("Orbits are labelled
     and ordered following the sixteen orbits of Bremner [11]").
   - *Right text:* "…treated elsewhere, apart from Bremner \cite{Bremner2001} and Auel and Singer \cite{AuelSinger},
     who study the octic surfaces X_T rather than the double planes B_T".

9. **Line 984: the Tate conjecture for K3 surfaces.**
   - *Wrong:* "For K3 surfaces the Tate conjecture is a theorem \cite{Charles2013,MadapusiPera2015}" has no
     characteristic qualifier. Charles 2013, Corollary 2, covers p ≥ 5. Madapusi Pera 2015, Theorem 1, covers
     characteristic ≠ 2. Characteristic 2 is Kim-Madapusi Pera 2016, Theorem 2.
   - *Right text:* "For K3 surfaces in odd characteristic the Tate conjecture is a theorem
     \cite{Charles2013,MadapusiPera2015}, but we do not need it."
   - Alternatively keep the sentence and add `KimMadapusiPera2016` (Forum Math. Sigma 4 (2016), e28,
     doi:10.1017/fms.2016.23, from `PICARD-REFS.bib`).

10. **Line 286: Pardini 1991.** Add the locations. The splitting π_*O_X = ⊕_χ L_χ^{-1} is formula (1.1) of §1, for
    X normal and Y smooth. The canonical sheaf is Proposition 4.1(c), "(π_*ω_X)^(χ) = ω_Y ⊗ L_{χ^{-1}}", for X and Y
    smooth (read on the GDZ scan).
    - *Right text:* "(see Pardini \cite[(1.1) and Proposition~4.1(c)]{Pardini1991} for the corresponding
      decomposition of the structure sheaf and of the canonical sheaf)".
    - Theorem 2.1 of Pardini (building data) is not used by the paper and need not be cited.

11. **Line 956: Liu-Lorenzini-Raynaud.**
    - *Right text:* "The order of the Brauer group is a square \cite[Theorem~1]{LLR2005} (see also the corrigendum
      \cite{LLR2018}, which leaves this conclusion unchanged)".
    - LLR 2005, Theorem 1, verbatim: "Let k be a finite field, of characteristic p. Let X/k be a smooth proper
      geometrically connected surface. Assume that for some prime ℓ, the ℓ-part of the group Br(X) is finite. Then
      |Br(X)| is a square." Its hypothesis is supplied by Milne's Theorem 6.1 (finiteness of Br), as the paper says.
    - The corrigendum restates their Corollary 3 with the corrected formula and "|Br(X)| is a square".
    - `refs.bib` data for both entries are correct (Invent. Math. 159 (2005) 673–676; 214 (2018) 593–604).

12. **Lines 1176–1177: Fang-Nguyen-Wu-Zhang.**
    - *Issue:* the cited statement is item (4) of Remark 2.4 and concerns eight lines in general position, verbatim:
      "There is a unique double cover of P2 branched along eight lines. This surface is a special Horikawa surface
      studied in [Hor76, Theorem 1.6(i)] with 28 A1-singularities, whose numerical invariants are K^2 = 2, p_g = 3,
      q = 0, and h^{1,1} = 38 (after resolving the A1-singularities)."
    - *Right text:* "Double planes branched along eight lines in general position are special Horikawa surfaces with
      K²=2 (see \cite[Remark~2.4(4)]{FNWZ}); ours have in addition triple points, which give rational double points of
      type D₄, so the minimal resolution has the same invariants (Lemma~\ref{lem:doubleplane})".

13. **Lines 1167–1169: the Kummer surface for type 6p.**
    - *Issue:* the construction is called "classical" without a reference.
    - *Right text:* add "\cite[§5.2.1]{Hunt1996}". In the arXiv version (alg-geom/9503018), §5.2.1 reads: "Suppose
      there is a conic which is tangent to all six lines. Then the inverse image of this quadric is a P1 , which, as is
      easily checked, has self-intersection number 4 − 6 = −2, so the double cover has 16 exceptional cycles, hence
      ̺ = 17. It is in fact easy to see that the surface S is in this case a classical Kummer surface".
    - Correction 14 covers the section number.

14. **`refs.bib`, `Hunt1996`.** The section numbers available to us are those of the arXiv version. Add
    `note = {arXiv:alg-geom/9503018; section numbers refer to this version}`, or check the chapter's numbering in
    the book (Lecture Notes in Math. 1637, 222–254, doi:10.1007/BFb0094406, data verified).

15. **Line 257: quotation.**
    - *Issue:* the quotation starts with "the resolution", but the source sentence starts with a capital ("The
      resolution Ṽ has torsion-free geometric Picard group, with geometric Picard rank 518 ≤ ρ(Ṽ_Q̄) ≤ 544.").
    - *Right text:* "``[t]he resolution …''", or quote it as at line 1685, which is exact.

16. **Line 929: Maulik-Poonen (optional precision).** Proposition 3.6 is stated for a smooth proper morphism over a
    noetherian base. In mixed characteristic it gives injectivity only after ⊗Z[1/p] (part (b)), plus ρ(X_s̄) ≥ ρ(X_t̄)
    (part (c)). That suffices for the integral statement modulo torsion used in Proposition `prop:vanluijk`.
    - *Right text:* "see also \cite[Proposition~3.6(b),(c)]{MaulikPoonen}".
    - The paper's appeal to van Luijk Proposition 2.2 / Corollary 2.3 is exact. Proposition 2.2 gives injections
      "NS(S̄) ⊗ Q_l ↪ NS(S̃̄) ⊗ Q_l ↪ H²_ét(S̃̄, Q_l)(1) of finite dimensional inner product spaces"; Corollary 2.3
      bounds the ranks by the Frobenius eigenvalues λ with λ/q a root of unity.

17. **`refs.bib` (optional, uniformity).** `PICARD-REFS.bib` has DOIs for all journal entries; `refs.bib` has none.
    Checked DOIs, if the journal style wants them:
    - Bremner1999 10.4064/aa-88-3-289-297; Bremner2001 10.4064/aa99-3-6; Boyer2005 10.1007/BF02985794;
    - BTVA 10.2140/ant.2022.16.1377; Beauville2014 10.5802/jep.5; Pardini1991 10.1515/crll.1991.417.191;
    - vanLuijk2007 10.2140/ant.2007.1.1; ElsenhansJahnel2011 10.2140/ant.2011.5.1027;
      MaulikPoonen 10.1215/00127094-1699490;
    - Charles2014 10.2140/ant.2014.8.1; Charles2013 10.1007/s00222-012-0443-y;
      MadapusiPera2015 10.1007/s00222-014-0557-5;
    - Milne1975 10.2307/1971042; LLR2005 10.1007/s00222-004-0403-2; LLR2018 10.1007/s00222-018-0809-x;
    - SchuttShioda 10.2969/aspm/06010051; GusicTadic 10.1016/j.jnt.2014.09.023;
      Hartshorne 10.1007/978-1-4757-3849-0;
    - HLTY 10.4310/CNTP.2020.v14.n4.a2; Hunt1996 10.1007/BFb0094406; vanGeemenTop 10.1112/S0024609306018170;
    - Edixhoven1992: Compositio has no DOI (numdam CM_1992__81_3_291_0).

## Verified without correction (for the record)

- **Theorem 2 of Auel-Singer (lines 525, 1682):** the Hodge diamond with h^{2,0} = 111, h^{1,1} = 544.
- **Theorem 3 (lines 256, 1683–1686):** the quotation at 1685 is exact.
- **Remark 5.2:** the expectation of maximality (lines 1699–1700).
- **Proposition 4.8 (line 1145):** the value 19 for one orbit, their running example (orbit 7).
- **Table 2 (lines 175, 1143–1148):**
  - all sixteen ρ values and node counts agree with Table 2 under the labels of `tab-k3.tex`;
  - Table 2's caption says "Orbits are labelled and ordered following the sixteen orbits of Bremner [11]";
  - "branch sextic" and "magic octic K3 surfaces" are their words;
  - orbit 4's sextic `xyz(x+y)(2x+y)(4x+2y−z)` has the four concurrent lines x, y, x+y, 2x+y (line 1160);
  - the discriminant-of-the-net description (line 1157) is their Mukai construction ("The determinant of the Gram
    matrix of this net of quadrics is a sextic curve C in P2").
- **Bremner 2001:**
  - Abstract §0: "we show that for each of these sixteen configurations there are infinitely many magic squares with
    the six entries being perfect squares" (line 114).
  - §0: "there apparently is known just one non-trivial magic square (together with its symmetries) with seven square
    entries" (lines 126–127).
  - §3, Category III = orbit 3 = type `6p`: "Theorem. The following 20 divisors generate NS(S, C) over Z" (lines 177,
    1150–1151). Auel-Singer, Remark 4.9: "Bremner [11, Section 3] showed that his octic K3 surface (corresponding to
    orbit 3) has maximal geometric Picard rank 20."
- **Bremner 1999** exhibits the seven-square example (p. 289–290: "other than to exhibit the magic square").
- **BTVA, Theorem 1.5 (line 311):** "The complex projective surface Xms ⊂ P8 that parametrizes 3×3 magic squares of
  squares is algebraically quasi-hyperbolic", with the definition "contains only finitely many curves of geometric
  genus 0 or 1".
- **Carlson (lines 312–314):** abstract: "the irreducible curves of geometric genus 0 on Ṽ are exactly the 256
  exceptional curves and the strict transforms of 128 conics".
- **Stoll-Testa:**
  - Theorem 1.2: "rank Pic S_Q̄ = dim H^{1,1}(S(C)) = 64. It is generated by an explicitly known set of curves";
  - Theorem 3.4: "free abelian group of rank 64, and it is generated by the classes of curves in G";
  - §7, "Curves of low degree on S̄", Theorems 7.1–7.3;
  - 48 A1 points, multidegree (2,2,2,2) in P⁶.
- **Beauville 2014, Corollary 2:** the cuboid surface is ρ-maximal, "obtained first in [ST10] with a very different
  method".
- **Edixhoven 1992, Proposition 3.4 (line 799):** "If the morphism f: X → S is smooth, and n := #G is invertible on
  X, then X^G is smooth over S." Compositio Math. 81 (1992), no. 3, 291–306, correct.
- **Milne 1975, Theorem 6.1 (line 950):** "Let X be a smooth projective surface over a finite field k of
  characteristic ≠ 2. If (T) holds for X/k then so also does (A-T)." All primes used are odd; the formula at line 953
  is (A-T) of his Introduction in absolute values.
- **Elsenhans-Jahnel (line 981):** §1.2 describes van Luijk's method and notes "Alternatively, one might use the
  Artin-Tate formula".
- **Charles 2014 (line 1128):** Theorem 1 and Remark 2 ("if ρ is odd, X satisfies the assumptions of the second part
  of the theorem").
- **Schütt-Shioda, Corollary 6.13 (lines 878, 1419):** Shioda-Tate, ρ(S) = 2 + Σ_v (m_v − 1) + rank E(K).
- **Gusić-Tadić, Theorem 1.1 (line 1423):** the specialisation criterion with condition (A) for curves with full
  2-torsion over Q(t). Whether the twist in Remark `rem:second` (line 1412) has full 2-torsion is outside this audit.
- **Hosono-Lian-Takagi-Yau (line 1165):** general six lines give a K3 of Picard number 16.
- **`AuelSingerCode`:** author, title and 2026 match Auel-Singer's reference [57]; commit `558c999…` (2026-08-16) is
  the repository's only commit.
- **Credit for the sixteen K3 values** (lines 175–179, 1141–1154): Auel-Singer Table 2, Testa-Várilly-Alvarado via
  Remark 4.9, Bremner §3 for `6p`. This matches `NOVELTY.md` and the agreed wording, apart from correction 7.
- **Other novelty claims:**
  - Theorems B, C, D new (line 332): agrees with `NOVELTY.md` rows 1a–1c;
  - eight-line double planes, no Picard numbers in the literature (line 1177): agrees with
    `PICARD-PRIOR-ART.md` §3.

## Citations that could not be verified (word cautiously)

- **Boyer 2005** (Math. Intelligencer 27 (2005), no. 2, 52–64; data verified on Crossref): full text not obtained,
  only the opening. "See Boyer for the history" (line 114) is safe as a pointer; cite nothing more specific from it.
- **Shioda 1982** (Fermat surfaces), if added under correction 4: not obtained; journal data not verified. Keep the
  claim generic ("Picard numbers of Fermat surfaces are known, see Shioda").
- **Testa and Várilly-Alvarado 2014:** known only through Auel-Singer, Remark 4.9 (correction 7).
- **Hartshorne, Theorem V.1.9 (line 1731):** the book was not re-read. The theorem is the Hodge index theorem (D·H = 0,
  D ≢ 0 ⇒ D² < 0). The consequence used, at most one positive eigenvalue of any Gram matrix, is the signature
  statement usually given as Remark V.1.9.1. Cite "\cite[Theorem~V.1.9 and Remark~V.1.9.1]{Hartshorne}" after
  checking the book, or phrase it as "a consequence of the Hodge index theorem".
- **Hunt 1996:** section numbers checked only in the arXiv version (correction 14).
- **Horikawa 1976 and Mukai's isogeny** are not cited by the paper; FNWZ and Auel-Singer are cited for them. That is
  the cautious choice; keep it.
- **The posted matrix and the referee's entry-level findings** (lines 1737–1757) rest on the repository's scripts,
  not on literature. Nothing in the literature confirms or contradicts them beyond the issue (correction 6).
