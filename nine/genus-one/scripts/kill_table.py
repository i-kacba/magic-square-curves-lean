"""Which pairs (d, S1) survive Miyaoka's inequalities AND the explicit differentials (PART2.md, section 5).

usage:  python3 kill_table.py            (exact rational arithmetic, about a minute)

A curve of geometric genus 1 on the resolved nine-square surface has a plane image of degree d
with multiplicities m_P at the eight triple points.  Necessary conditions used here:

  (M)  the three Miyaoka inequalities with S1 = sum m_P, S2 = sum m_P^2  (REPORT.md 5.5);
  (B)  Bezout on each cell line and on the lines x1 = 0, x2 = 0 (each through three triple
       points): the multiplicities at the triple points of the line add up to <= d;
  (T)  Theorem 7.7:  m_B >= m_A;
  (F)  for a differential with twist -j*h and pole orders p_P along the exceptional curves:
       sum_P p_P m_P >= j*d,  UNLESS the plane image is an integral curve of its web
       (Proposition 3.3).  So (F) is a statement about curves that are not leaves.

All conditions are convex in m and invariant under the dihedral group once every form is taken
with its images, and S2 is strictly convex; so if some integer vector m satisfies them, so does
its average over the group, which has the shape (alpha, alpha, beta, beta, gamma x 4) with
S2 not larger.  The script therefore minimises S2 = 2 alpha^2 + 2 beta^2 + 4 gamma^2 exactly over
the polygon cut out by (B), (T), (F) in the plane 2 alpha + 2 beta + 4 gamma = S1 and tests (M)
with that value.  A pair (d, S1) reported as killed has no admissible multiplicity vector at
all; a surviving pair may or may not have one (the relaxation is real and symmetric).

Forms are read from ../data/kill_forms.json: entries {name, j, pA, pB, pO, leaves}, where
pA, pB, pO are the sums of the pole orders over the triple points of types A, B, O and
'leaves' says what is known about the integral curves of the web.
"""
import json
import os
from fractions import Fraction as Fr

from survivors import survives

HERE = os.path.dirname(os.path.abspath(__file__))


def min_s2(S1, cons):
    """cons: list of (a, b, c) meaning a*alpha + b*beta + c >= 0, with gamma = (S1 - 2 alpha - 2 beta)/4.
    Returns the minimum of S2 over the polygon, or None if it is empty."""
    def f(al, be):
        ga = (S1 - 2 * al - 2 * be) / 4
        return 2 * al * al + 2 * be * be + 4 * ga * ga

    def ok(al, be):
        return all(a * al + b * be + c >= 0 for a, b, c in cons)

    cands = [(Fr(S1, 8), Fr(S1, 8))]
    # f = 3 al^2 + 3 be^2 + 2 al be - S1 (al + be) + S1^2/4 ; gradient = (6 al + 2 be - S1, 6 be + 2 al - S1)
    for a, b, c in cons:
        if a == 0 and b == 0:
            continue
        # direction (b, -a) along the line; point p0 on it
        if b != 0:
            p0 = (Fr(0), Fr(-c, b))
        else:
            p0 = (Fr(-c, a), Fr(0))
        dx, dy = Fr(b), Fr(-a)
        # minimise g(t) = f(p0 + t (dx, dy)): g'(t) = grad . dir = 0
        A2 = 6 * dx * dx + 6 * dy * dy + 4 * dx * dy
        B1 = (6 * p0[0] + 2 * p0[1] - S1) * dx + (6 * p0[1] + 2 * p0[0] - S1) * dy
        if A2 != 0:
            t = -B1 / A2
            cands.append((p0[0] + t * dx, p0[1] + t * dy))
    for i in range(len(cons)):
        for k in range(i + 1, len(cons)):
            a1, b1, c1 = cons[i]
            a2, b2, c2 = cons[k]
            det = a1 * b2 - a2 * b1
            if det != 0:
                cands.append((Fr(-c1 * b2 + c2 * b1, det), Fr(-a1 * c2 + a2 * c1, det)))
    vals = [f(al, be) for al, be in cands if ok(al, be)]
    return min(vals) if vals else None


def constraints(d, S1, forms, thm77=True, bezout=True):
    cons = [(1, 0, 0), (0, 1, 0), (-2, -2, S1)]                       # alpha, beta, gamma >= 0
    if bezout:
        cons += [(-2, -2, d),                                          # centre line: A, A, B, B
                 (Fr(-1, 2), Fr(1, 2), d - Fr(S1, 4)),                 # lines (+-1,0),(0,+-1): alpha + gamma <= d
                 (1, 0, d - Fr(S1, 2)),                                # lines (+-1,+-1): 2 gamma + beta <= d
                 (0, 1, d - Fr(S1, 2))]                                # x1 = 0, x2 = 0: alpha + 2 gamma <= d
    if thm77:
        cons.append((-1, 1, 0))                                        # beta >= alpha
    for fm in forms:
        # pA alpha + pB beta + pO gamma >= j d
        pA, pB, pO, j = fm["pA"], fm["pB"], fm["pO"], fm["j"]
        cons.append((pA - Fr(pO, 2), pB - Fr(pO, 2), Fr(pO * S1, 4) - j * d))
    return cons


if __name__ == "__main__":
    forms = json.load(open(os.path.join(HERE, "..", "data", "kill_forms.json")))
    DMAX = 153
    base = [(d, S1) for d in range(1, DMAX + 1) for S1 in range(0, 3 * d + 1) if survives(d, S1, Fr(S1 * S1, 8))]
    print("pairs surviving Miyaoka with S2 = S1^2/8: %d (%d with d >= 6)" % (len(base), sum(d >= 6 for d, _ in base)))
    steps = [("Bezout", dict(forms=[], thm77=False)), ("+ Theorem 7.7 (m_B >= m_A)", dict(forms=[], thm77=True))]
    acc, labels = [], []
    for fm in forms:
        if fm["step"] not in labels:
            labels.append(fm["step"])
    for lab in labels:
        acc = acc + [fm for fm in forms if fm["step"] == lab]
        steps.append(("+ %s (%d inequalities)" % (lab, sum(fm["step"] == lab for fm in forms)),
                      dict(forms=list(acc), thm77=True)))
    table = {}
    for label, kw in steps:
        alive = []
        for d, S1 in base:
            s2 = min_s2(S1, constraints(d, S1, **kw))
            if s2 is not None and survives(d, S1, s2):
                alive.append((d, S1))
        table[label] = alive
        degs = sorted({d for d, _ in alive if d >= 6})
        big = [x for x in alive if x[0] >= 6]
        ratios = [Fr(s, d) for d, s in big]
        print("%-50s %5d pairs (d >= 6: %4d; degrees %d..%d, %d of them; S1/d in [%.3f, %.3f])"
              % (label, len(alive), len(big), degs[0] if degs else 0, degs[-1] if degs else 0, len(degs),
                 float(min(ratios)) if ratios else 0, float(max(ratios)) if ratios else 0))
    last = table[steps[-1][0]]
    print("\nafter all steps, surviving S1 for small d:")
    for d in range(1, 21):
        s = sorted(S1 for dd, S1 in last if dd == d)
        print("  d = %2d: %s" % (d, ("%d..%d (%d values)" % (s[0], s[-1], len(s))) if s else "none"))
    with open(os.path.join(HERE, "..", "data", "kill_table.json"), "w") as fh:
        json.dump({label: alive for label, alive in table.items()}, fh)
