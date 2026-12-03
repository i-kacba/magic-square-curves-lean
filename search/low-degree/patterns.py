"""Forced square classes of odd-place patterns (PART2.md, section 2; output PATTERNS.md).

A pattern for a cell set A is a multiset of B <= 4 odd places; each place is either
  - a *crossing place*: a Q-rational place of the normalisation over one of the 20 crossing
    points p of the nine cell lines, with a non-empty set O of cells of A through p that have
    odd order there (the other cells of A through p, if any, have even order there), or
  - a *free place*: any other odd place (over a point on a single cell line, or not Q-rational);
    it is odd for exactly the cells in its set O (a single cell if the image is not a crossing
    point; for an irrational place over a crossing point, any non-empty subset).
Parity: every cell of A is odd at a number of places of one fixed parity (the degree of the
curve mod 2).  The relation group is N = {n in F_2^A of even weight : |n & O| even for every
place}.  Lemma F (PART2.md): at a crossing place over p, every n in N avoiding the cells of A
through p has kappa_n = class of prod_{c in n} l_c(p).  All these values lie in <-1, 2, 3>, so
classes are 3-bit vectors.

For every configuration (7a..7h, 8a..8c) and every pattern, this script decides whether the
forced classes are consistent (a homomorphism on their span), and whether they are all trivial.
Run: .venv/bin/python -I search/low-degree/patterns.py   (a few minutes)
Writes search/low-degree/patterns.json and PATTERNS.md.
"""
import itertools
import json
import os
import sys
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
SYMS = [((p0, p1), (s0, s1)) for (p0, p1) in ((0, 1), (1, 0)) for s0 in (1, -1) for s1 in (1, -1)]


def prim(v):
    g = 0
    for x in v:
        g = gcd(g, abs(x))
    v = [x // g for x in v]
    for x in v:
        if x != 0:
            if x < 0:
                v = [-y for y in v]
            break
    return tuple(v)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def lval(c, p):
    return p[0] + c[0] * p[1] + c[1] * p[2]


def class_bits(v):
    """3-bit vector of the class of a non-zero integer v in <-1, 2, 3> (asserts no other primes)."""
    assert v != 0
    b = 1 if v < 0 else 0
    v = abs(v)
    for k, p in ((1, 2), (2, 3)):
        e = 0
        while v % p == 0:
            v //= p
            e += 1
        if e % 2:
            b |= 1 << k
    assert v == 1, v
    return b


def bits_name(b):
    if b == 0:
        return '1'
    n = (-1 if b & 1 else 1) * (2 if b & 2 else 1) * (3 if b & 4 else 1)
    return str(n)


def crossing_points():
    pts = {}
    for c1, c2 in itertools.combinations(CELLS, 2):
        p = prim(cross((1, c1[0], c1[1]), (1, c2[0], c2[1])))
        pts.setdefault(p, set()).update((c1, c2))
    return {p: frozenset(cs) for p, cs in pts.items()}


CP = crossing_points()
assert len(CP) == 20


def configurations():
    d = json.load(open(os.path.join(HERE, '..', '..', 'surfaces', 'invariants', 'configurations.json')))
    out = []
    for c in d['configurations']:
        if c['k'] in (7, 8):
            out.append((c['name'], tuple(sorted(tuple(x) for x in c['cells'])), c['stabiliser_ij']))
    return out


def parity(x):
    return bin(x).count('1') & 1


def f2_solve_consistent(constraints):
    """constraints: list of (n_mask, class_bits).  Is there a homomorphism kappa with kappa(n) = cls?
    Gaussian elimination on augmented rows (n_mask | cls << 16)."""
    basis = {}
    for n, cls in constraints:
        row = n | (cls << 16)
        while row & 0xFFFF:
            p = (row & 0xFFFF).bit_length() - 1
            if p in basis:
                row ^= basis[p]
            else:
                basis[p] = row
                break
        else:
            if row:          # 0 = non-zero class: inconsistent
                return False, len(basis)
    return True, len(basis)


def analyse(A, places, Nbasis_cache=None):
    """places: list of (O_mask, point or None).  Returns status dict."""
    k = len(A)
    full = (1 << k) - 1
    Os = [o for o, _ in places]
    # relation group N
    N = [n for n in range(1 << k) if parity(n) == 0 and all(parity(n & o) == 0 for o in Os)]
    dimN = len(N).bit_length() - 1
    constraints = []
    for o, p in places:
        if p is None:
            continue
        through = 0
        for idx, c in enumerate(A):
            if c in CP[p]:
                through |= 1 << idx
        vals = [class_bits(lval(c, p)) if not (through >> idx & 1) else None for idx, c in enumerate(A)]
        for n in N:
            if n == 0 or n & through:
                continue
            cls = 0
            for idx in range(k):
                if n >> idx & 1:
                    cls ^= vals[idx]
            constraints.append((n, cls))
    consistent, rank_forced = f2_solve_consistent(constraints)
    trivial = consistent and all(cls == 0 for _, cls in constraints)
    return {'dimN': dimN, 'forced_rank': rank_forced, 'consistent': consistent,
            'all_trivial': trivial, 'nontrivial_classes': sorted({bits_name(c) for _, c in constraints if c})}


def place_types(A, allow_free):
    """All possible places for cell set A: (O_mask, point) with point None for a free place."""
    idx = {c: n for n, c in enumerate(A)}
    types = []
    for p, cs in CP.items():
        T = [c for c in A if c in cs]
        for r in range(1, len(T) + 1):
            for O in itertools.combinations(T, r):
                types.append((sum(1 << idx[c] for c in O), p))
    if allow_free:
        for c in A:
            types.append((1 << idx[c], None))
        # irrational places over crossing points may be odd for several cells: free with |O| >= 2
        for p, cs in CP.items():
            T = [c for c in A if c in cs]
            for r in range(2, len(T) + 1):
                for O in itertools.combinations(T, r):
                    t = (sum(1 << idx[c] for c in O), None)
                    if t not in types:
                        types.append(t)
    return types


def describe(A, places):
    out = []
    for o, p in places:
        cells = [A[i] for i in range(len(A)) if o >> i & 1]
        where = 'free' if p is None else '(%d:%d:%d)' % p
        out.append('%s odd %s' % (where, ' '.join('(%d,%d)' % c for c in cells)))
    return '; '.join(out)


def canonical_pattern(A, places, stab):
    """Canonical form of a pattern under the stabiliser of A (signed permutations)."""
    best = None
    for g in stab:
        perm, sg = g
        def gc(c):
            return (sg[0] * c[perm[0]], sg[1] * c[perm[1]])
        def gp(p):
            SD = (p[1], p[2])
            return prim((p[0], sg[0] * SD[perm[0]], sg[1] * SD[perm[1]]))
        img = []
        for o, p in places:
            cells = tuple(sorted(gc(A[i]) for i in range(len(A)) if o >> i & 1))
            img.append((cells, gp(p) if p is not None else None))
        img = tuple(sorted(img, key=lambda x: (x[1] is None, x)))
        if best is None or img < best:
            best = img
    return best


def stabiliser(A):
    S = set(A)
    out = []
    for g in SYMS:
        perm, sg = g
        if {(sg[0] * c[perm[0]], sg[1] * c[perm[1]]) for c in A} == S:
            out.append(g)
    return out


def run(allow_free, max_free):
    results = {}
    for name, A, _ in configurations():
        k = len(A)
        full = (1 << k) - 1
        types = place_types(A, allow_free)
        stab = stabiliser(A)
        stats = {'patterns_parity_ok': 0, 'inconsistent': 0, 'forced_nontrivial': 0,
                 'trivial_fully_forced': 0, 'trivial_partly_forced': 0, 'unconstrained': 0}
        survivors = {}
        for B in (2, 3, 4):
            for combo in itertools.combinations_with_replacement(range(len(types)), B):
                places = [types[t] for t in combo]
                if sum(1 for _, p in places if p is None) > max_free:
                    continue
                # a free place odd for >= 2 cells lies over their crossing point and is not
                # Q-rational, so it comes with at least one Galois conjugate (same set O)
                if any(p is None and bin(o).count('1') >= 2 and places.count((o, p)) < 2
                       for o, p in places):
                    continue
                x = 0
                for o, _ in places:
                    x ^= o
                if x not in (0, full):
                    continue
                stats['patterns_parity_ok'] += 1
                res = analyse(A, places)
                if not res['consistent']:
                    stats['inconsistent'] += 1
                elif not res['all_trivial']:
                    stats['forced_nontrivial'] += 1
                elif res['forced_rank'] == 0:
                    stats['unconstrained'] += 1
                elif res['forced_rank'] == res['dimN']:
                    stats['trivial_fully_forced'] += 1
                    key = canonical_pattern(A, places, stab)
                    survivors.setdefault(key, (places, res, B))
                else:
                    stats['trivial_partly_forced'] += 1
                    key = canonical_pattern(A, places, stab)
                    survivors.setdefault(key, (places, res, B))
        results[name] = {'A': A, 'stats': stats,
                         'survivors': [{'pattern': describe(A, pl), 'B': B, 'dimN': r['dimN'],
                                        'forced_rank': r['forced_rank'],
                                        'fully_forced': r['forced_rank'] == r['dimN']}
                                       for key, (pl, r, B) in sorted(survivors.items(), key=lambda x: str(x[0]))]}
        print(name, 'free<=%d' % max_free, stats, 'survivor orbits', len(survivors), flush=True)
    return results


COINC = {d: prim((0, d[0], d[1])) for d in [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1)]}


def coincidence_line_of(points):
    """The coincidence line containing all the given points, or None."""
    for d, L in COINC.items():
        if all(sum(a * b for a, b in zip(L, p)) == 0 for p in points):
            return L
    return None


def survivor_points(pattern):
    import re
    return {tuple(int(x) for x in m.split(':')) for m in re.findall(r'\((-?\d+:-?\d+:-?\d+)\)', pattern)}


def write_markdown(out):
    md = ['# Odd-place patterns with trivial forced square classes', '',
          'Generated by `patterns.py`; see PART2.md, section 2. A pattern for a seven- or eight-cell set `A`',
          'is a multiset of at most four odd places of a curve over Q (counted geometrically): *crossing',
          'places* (Q-rational places over one of the 20 crossing points, odd for a non-empty set of cells of',
          '`A` through that point) and *free places* (odd for one cell, over a point of a single cell line;',
          'or irrational places over a crossing point, which come with their Galois conjugates). By Lemma F',
          'every relation avoiding the cells through a crossing place has a class forced by the values of',
          'the cells there (ARRANGEMENT-CLASSES.md). A pattern *survives* if these forced classes are',
          'consistent and all trivial. Counts are of patterns (not orbits); survivors are listed up to the',
          'stabiliser of `A`.', '']
    for mode, title in (('crossing_only', 'All odd places are crossing places'),
                        ('one_free', 'At most one free place'),
                        ('two_free', 'At most two free places')):
        md += ['## ' + title, '',
               '| configuration | patterns (parity ok) | inconsistent | forced non-trivial | survive, all classes forced | survive, some classes free | no forced class | survivor orbits | survivor orbits with crossing places on one coincidence line |',
               '|---|---|---|---|---|---|---|---|---|']
        for name, r in out[mode].items():
            st = r['stats']
            coll = sum(1 for sv in r['survivors'] if coincidence_line_of(survivor_points(sv['pattern'])) is not None)
            md.append('| %s | %d | %d | %d | %d | %d | %d | %d | %d |' % (
                name, st['patterns_parity_ok'], st['inconsistent'], st['forced_nontrivial'],
                st['trivial_fully_forced'], st['trivial_partly_forced'], st['unconstrained'],
                len(r['survivors']), coll))
        md.append('')
        odd = [(name, sv) for name, r in out[mode].items() for sv in r['survivors']
               if coincidence_line_of(survivor_points(sv['pattern'])) is None]
        if odd:
            md += ['Survivors whose crossing places are **not** on one coincidence line:', '']
            for name, sv in odd:
                md.append('- `%s` (B = %d, forced %d of %d relation dimensions): %s' % (
                    name, sv['B'], sv['forced_rank'], sv['dimN'], sv['pattern']))
            md.append('')
        else:
            md += ['Every survivor has all its crossing places on one coincidence line.', '']
    md += ['## Survivor list, all odd places crossing places', '']
    for name, r in out['crossing_only'].items():
        md.append('- **%s**: ' % name + '; '.join('[%s]' % sv['pattern'] for sv in r['survivors']))
    with open(os.path.join(HERE, 'PATTERNS.md'), 'w') as fh:
        fh.write('\n'.join(md) + '\n')


def main():
    out = {}
    out['crossing_only'] = run(False, 0)
    out['one_free'] = run(True, 1)
    out['two_free'] = run(True, 2)
    with open(os.path.join(HERE, 'patterns.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    write_markdown(out)


if __name__ == '__main__' and '--validate' not in sys.argv:
    main()


def validate_lines():
    """Check Lemma F against the line census: the forced classes of each line's own pattern must
    lie in the relation-constant group computed by the census (and be consistent)."""
    d = json.load(open(os.path.join(HERE, 'census_lines.json')))
    bad = checked = 0
    unexplained = []
    for rec in d['records']:
        if rec['k'] < 7:
            continue
        A = tuple(sorted(tuple(c) for c in rec['cells']))
        P, Q = [tuple(x) for x in rec['curve']['crossing_points'][:2]]
        groups = {}
        for idx, c in enumerate(A):
            a, b = lval(c, P), lval(c, Q)
            if (a, b) == (0, 0):
                break
            pt = prim(tuple(-b * P[k] + a * Q[k] for k in range(3)))  # zero of a x + b y at x = -b, y = a
            groups.setdefault(pt, 0)
            groups[pt] |= 1 << idx
        else:
            places = [(o, pt if pt in CP else None) for pt, o in groups.items()]
            res = analyse(A, places)
            span = {0}
            for kap in rec['field_generators']:
                kb = class_bits(kap)
                span |= {x ^ kb for x in span}
            ok = res['consistent'] and all(class_bits(int(x)) in span for x in res['nontrivial_classes'])
            checked += 1
            if rec['field_generators'] and not res['nontrivial_classes']:
                unexplained.append((rec['curve']['equation_text'], rec['mask']))
            if not ok:
                bad += 1
                print('MISMATCH', rec['curve']['equation_text'], rec['mask'], res, rec['field_generators'])
    print('line records checked:', checked, 'mismatches:', bad)
    print('records with non-trivial census field but no non-trivial forced class:', unexplained)


if __name__ == '__main__' and '--validate' in sys.argv:
    validate_lines()
