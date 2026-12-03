"""Lemmas O and O' of PART3.md section 6: which survivor patterns of Theorem P can a rational plane curve
of degree d (through P_0 = (1:0:0), for Lemma O) realise?

Local fact.  Let P be a place of the normalisation over a crossing point p, of multiplicity m_P, and K the
kept cells through p.  Every line through p has order m_P at P except the tangent line, whose order is
larger.  So the odd set O at P satisfies: m_P odd and |K - O| <= 1 (if |K - O| = 1, the missing cell is the
tangent); or m_P even and |O| <= 1 (if |O| = 1, that cell is the tangent).

Lemma O.  If C has degree d and passes through P_0, then for every line L through P_0 other than C (form
lam, no m-term): 1 + sum of m_P over the odd places over crossing points of L <= sum of ord_P(lam) = d.

Lemma O'.  If C is rational of degree d: sum over crossing points p of delta_p <= (d-1)(d-2)/2, where
delta_p >= sum_P m_P (m_P - 1)/2 + sum_{P < P'} (m_P m_P' + [P, P' have the same tangent]).

Both hold for geometric places, so they also cover the irrational places over a crossing point, which
PATTERNS.md lists as free places with two or more odd cells (their point is the common point of those
cells).  The script tries every admissible parity of m_P at every located place (m_P = 1 or 2, the
smallest values; larger ones only increase both left-hand sides) and excludes a pattern when no choice
passes.  Free places with one odd cell carry no position and are ignored.

Run: .venv/bin/python -I search/low-degree/origin_bezout.py   (seconds)
"""
import collections
import itertools
import json
import os
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import realise_survivors as rs  # noqa: E402


def places(text):
    """Pattern text -> list of (point or None, odd cells)."""
    out = []
    for part in text.split(';'):
        pt = re.search(r'\((-?\d+):(-?\d+):(-?\d+)\)', part)
        cells = frozenset(tuple(int(x) for x in m.split(','))
                          for m in re.findall(r'\((-?\d+,-?\d+)\)', part))
        out.append((tuple(int(x) for x in pt.groups()) if pt else None, cells))
    return out


def through(c, p):
    return p[0] + c[0] * p[1] + c[1] * p[2] == 0


def normal(p):
    g = [x for x in p if x][0]
    return tuple(Fraction(x, g) for x in p)


def meet(cells):
    """The common point of two or more cell lines (a crossing point)."""
    (i1, j1), (i2, j2) = sorted(cells)[:2]
    a, b = (1, i1, j1), (1, i2, j2)
    p = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    assert all(through(c, p) for c in cells)
    return normal(p)


def line_through_origin(p):
    """Normalised (S-coefficient, D-coefficient) of the line through P_0 and p = (m:S:D)."""
    a, b = p[2], -p[1]                   # p2*S - p1*D = 0
    g = [x for x in (a, b) if x][0]
    return (Fraction(a, g), Fraction(b, g))


def name(line):
    a, b = line
    return {(1, 0): 'S=0', (0, 1): 'D=0', (1, -1): 'S=D', (1, 1): 'S=-D'}.get((a, b), '%sS%+sD=0' % (a, b))


def options(A, p, odd):
    """Admissible (m_P, tangent cell or None) at a place over p with odd set `odd`."""
    K = {c for c in A if through(c, p)}
    assert odd <= K
    out = []
    if len(K - odd) <= 1:
        out.append((1, next(iter(K - odd)) if K - odd else None))
    if len(odd) == 1:
        out.append((2, next(iter(odd))))
    return out


def test(A, text, d, origin):
    """None if some choice of multiplicities passes Lemma O' (and Lemma O when origin), else the reason."""
    located = []
    for p, odd in places(text):
        if p is None and len(odd) >= 2:
            p = meet(odd)
        if p is not None:
            located.append((normal(p), odd))
    choices = [options(A, p, odd) for p, odd in located]
    if any(not ch for ch in choices):
        return 'no multiplicity'
    reasons = set()
    for pick in itertools.product(*choices):
        at = collections.defaultdict(list)
        for (p, _), mt in zip(located, pick):
            at[p].append(mt)
        delta = 0
        for lst in at.values():
            delta += sum(m * (m - 1) // 2 for m, _ in lst)
            delta += sum(m1 * m2 + (t1 is not None and t1 == t2)
                         for (m1, t1), (m2, t2) in itertools.combinations(lst, 2))
        bad = []
        if delta > (d - 1) * (d - 2) // 2:
            bad.append('delta')
        if origin:
            per_line = collections.defaultdict(int)
            for (p, _), (m, _) in zip(located, pick):
                per_line[line_through_origin(p)] += m
            if per_line and 1 + max(per_line.values()) > d:
                bad.append('line ' + name(max(per_line, key=per_line.get)))
        if not bad:
            return None
        reasons.add(' and '.join(bad))
    return '; '.join(sorted(reasons))


def main():
    sv = rs.survivors()
    result = {}
    for d in range(1, 7):
        todo = [s for s in sv if rs.admissible(s[1], s[2], d)]
        out = {'systems': len(todo)}
        for origin in (False, True):
            rows = []
            for cfg, A, masks, mode, text in todo:
                why = test(A, text, d, origin)
                rows.append({'config': cfg, 'mode': mode, 'pattern': text, 'excluded': why is not None,
                             'reason': why})
            key = 'through_P0' if origin else 'any'
            out[key] = {'excluded': sum(r['excluded'] for r in rows),
                        'by_mode': dict(collections.Counter(
                            '%s %s' % (r['mode'], 'excluded' if r['excluded'] else 'open') for r in rows)),
                        'open': [r for r in rows if not r['excluded']]}
            print(d, key, 'systems', len(rows), 'excluded', out[key]['excluded'], out[key]['by_mode'], flush=True)
        result[d] = out
    with open(os.path.join(HERE, 'origin_bezout.json'), 'w') as fh:
        json.dump(result, fh, indent=1, default=str)


if __name__ == '__main__':
    main()
