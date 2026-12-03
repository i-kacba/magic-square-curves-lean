"""Shared combinatorics of the two product-quotient seven-square surfaces 7f and 7a (hourglass track).

Each is (birationally) an abelian cover of P^1 x P^1 with group G = Z/4 x Z/2 x Z/2, given by Kummer generators
(W, s, t) of orders (4, 2, 2), branched along four vertical and four horizontal lines.  CONFIGS stores the
valuations of (W^4, s^2, t^2) along each branch line (at infinity: minus the degree):

7f (exotic/REPORT.md, review §1):  W^4 = (u1-1)(u1^2+u1+1)^3 u2^3 (u2-1)^3 (u2^2+u2+1),
    s^2 = (u1-w)(u1-1)(u2-w)(u2-1),  t^2 = (u1-w^2)(u1-1)(u2-w^2)(u2-1).
7a (PART2.md §3):  W^4 = (p^3-p)^3 (q^3-q),  s^2 = p(p-1) q(q-1),  t^2 = p(p+1) q(q+1).

Functions: inertia elements, the crossing types (nodes / 1/4(1,1)), the factor genera, p_g, Chern numbers, and the
enumeration of numerically admissible ramification profiles for curves of bidegree (a, b).
"""
from fractions import Fraction as Fr
from itertools import product
from math import floor, ceil

CONFIGS = {
    '7f': {'B1': {'oo': (-7, -2, -2), '1': (1, 1, 1), 'w': (3, 1, 0), 'w2': (3, 0, 1)},
           'B2': {'0': (3, 0, 0), '1': (3, 1, 1), 'w': (1, 1, 0), 'w2': (1, 0, 1)},
           'inf2': (-8, -2, -2)},
    '7a': {'B1': {'0': (3, 1, 1), '1': (3, 1, 0), '-1': (3, 0, 1), 'oo': (-9, -2, -2)},
           'B2': {'0': (1, 1, 1), '1': (1, 1, 0), '-1': (1, 0, 1), 'oo': (-3, -2, -2)},
           'inf2': None},
}

def add(a, b): return ((a[0] + b[0]) % 4, (a[1] + b[1]) % 2, (a[2] + b[2]) % 2)
def mul(k, a): return ((k * a[0]) % 4, (k * a[1]) % 2, (k * a[2]) % 2)
def neg(a): return mul(3, a)
def order(a):
    for k in (1, 2, 4):
        if mul(k, a) == (0, 0, 0): return k
def wt(a): return Fr(0) if a == (0, 0, 0) else 1 - Fr(1, order(a))
def inertia(v): return (v[0] % 4, v[1] % 2, v[2] % 2)
G = list(product(range(4), range(2), range(2)))

def gammas(name):
    c = CONFIGS[name]
    return ({b: inertia(v) for b, v in c['B1'].items()}, {b: inertia(v) for b, v in c['B2'].items()})

def subgroup(gens):
    S = {(0, 0, 0)}; ch = True
    while ch:
        ch = False
        for x in list(S):
            for g in gens:
                y = add(x, g)
                if y not in S: S.add(y); ch = True
    return S

def crossings(name):
    g1, g2 = gammas(name)
    out = {}
    for b, b2 in product(g1, g2):
        img = subgroup([g1[b], g2[b2]])
        H = [(a, c) for a in range(4) for c in range(4) if add(mul(a, g1[b]), mul(c, g2[b2])) == (0, 0, 0)]
        assert not [h for h in H if (h[0] == 0) != (h[1] == 0)]
        typ = {1: 'smooth', 2: 'A1'}.get(len(H)) or ('1/4(1,1)' if (1, 1) in H else ('A3' if (1, 3) in H else str(H)))
        out[(b, b2)] = (len(G) // len(img), typ)
    return out

def h0K(data, a, b, c, inf_key):
    sumk = 0
    for p, v in data.items():
        if p == inf_key: continue
        r = Fr(a * v[0], 4) + Fr(b * v[1], 2) + Fr(c * v[2], 2)
        n = floor(r); f = r - n
        sumk += n + (1 if f > 0 else 0)
    v = data.get(inf_key, (0, 0, 0)) or (0, 0, 0)
    rx = Fr(a * v[0], 4) + Fr(b * v[1], 2) + Fr(c * v[2], 2)
    return max(0, ceil(sumk + rx - 1))

def invariants(name):
    c = CONFIGS[name]
    d1 = dict(c['B1']); d2 = dict(c['B2'])
    if c['inf2'] is not None: d2['oo'] = c['inf2']
    h1 = {x: h0K(d1, *x, 'oo') for x in G}; h2 = {x: h0K(d2, *x, 'oo') for x in G}
    g1, g2 = sum(h1.values()), sum(h2.values())
    pg = sum(h1[x] * h2[x] for x in G)
    cr = crossings(name)
    nodes = sum(n for n, t in cr.values() if t == 'A1'); quarter = sum(n for n, t in cr.values() if t == '1/4(1,1)')
    K2 = Fr(2 * (2 * g1 - 2) * (2 * g2 - 2), 16) - quarter
    e = Fr((2 - 2 * g1) * (2 - 2 * g2), 16) + nodes * Fr(3, 2) + quarter * Fr(7, 4)
    return dict(g1=g1, g2=g2, pg=pg, nodes=nodes, quarter=quarter, K2=K2, c2=e, chi=(K2 + e) / 12)

def partitions(n, maxpart=None):
    if maxpart is None: maxpart = n
    if n == 0: yield (); return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest

def delta_part(pts):
    """lower bound for the delta-invariant at the crossing points listed in pts (one u1-fibre): branches through
    the same point (beta, beta') with multiplicities mu = min(e1, e2) give sum mu(mu-1)/2 + sum_{i<j} mu_i mu_j"""
    at = {}
    for (bv, e1, b2, e2) in pts:
        if b2 is not None: at.setdefault(b2, []).append(min(e1, e2))
    d = 0
    for mus in at.values():
        d += sum(m * (m - 1) // 2 for m in mus)
        d += sum(mus[i] * mus[j] for i in range(len(mus)) for j in range(i + 1, len(mus)))
    return d

def profiles(name, a, b, genus=0, wmax=None, delta=False):
    """Numerically admissible ramification data for a curve C of genus `genus` (0 or 1) with maps x1, x2 of degrees
    a, b to the two P^1's: every point of C over a branch value of x1 or x2 is listed with its local degrees; a point
    over both is a crossing.  Conditions: fibre sums; Riemann-Hurwitz for x1 and x2 (ramification over the branch
    values at most 2a - 2 + 2 genus, resp. b); weight sum(1 - 1/ord m_y) <= 2 - 2 genus; with delta=True also the
    bound delta_part <= (a-1)(b-1) - genus for the image of bidegree (a, b) (additive over the u1-fibres, since every
    crossing lies in one of them).  Returns the list of profiles as (crossing points, non-crossing points over B1,
    over B2, weight)."""
    dmax = (a - 1) * (b - 1) - genus if delta else None
    if wmax is None: wmax = 2 - 2 * genus
    g1, g2 = gammas(name)
    B1 = list(g1); B2 = list(g2)
    results = []
    # per u1-branch value: a partition of a, each part either a crossing (b', e2) or non-crossing
    def fibre_options(bv):
        opts = []
        for part in partitions(a):
            # assign each part a target: None or (b2, e2)
            choices = [[None] + [(b2, e2) for b2 in B2 for e2 in range(1, b + 1)] for _ in part]
            seen = set()
            for ch in product(*choices):
                key = tuple(sorted(zip(part, [str(x) for x in ch])))
                if key in seen: continue
                seen.add(key)
                w = Fr(0); used = {b2: 0 for b2 in B2}; pts = []
                for e1, tg in zip(part, ch):
                    if tg is None:
                        m = mul(e1, g1[bv]); pts.append((bv, e1, None, 0))
                    else:
                        b2, e2 = tg; used[b2] += e2
                        m = add(mul(e1, g1[bv]), mul(e2, g2[b2])); pts.append((bv, e1, b2, e2))
                    w += wt(m)
                dl = delta_part(pts) if delta else 0
                if w <= wmax and all(used[x] <= b for x in B2) and (dmax is None or dl <= dmax):
                    opts.append((w, used, pts, sum(e - 1 for e in part), dl))
        return opts
    opts = {bv: fibre_options(bv) for bv in B1}
    def rec(i, w, used, pts, ram1, dl):
        if w > wmax or ram1 > 2 * a - 2 + 2 * genus or (dmax is not None and dl > dmax): return
        if i == len(B1):
            # fill the u2-fibres with non-crossing parts
            rem = {x: b - used[x] for x in B2}
            for parts in product(*[list(partitions(rem[x])) for x in B2]):
                w2 = w; ram2 = 0; extra = []
                for x, p in zip(B2, parts):
                    for e2 in p:
                        w2 += wt(mul(e2, g2[x])); extra.append((None, 0, x, e2))
                # ramification of x2 over B2 at crossing points too
                ram2 = sum(e2 - 1 for (_, _, x, e2) in pts if x is not None) + sum(e2 - 1 for (_, _, x, e2) in extra)
                if w2 <= wmax and ram2 <= 2 * b - 2 + 2 * genus:
                    results.append((tuple(pts), tuple(extra), w2))
            return
        bv = B1[i]
        for (wf, usedf, ptsf, ramf, dlf) in opts[bv]:
            u2 = {x: used[x] + usedf[x] for x in B2}
            if any(u2[x] > b for x in B2): continue
            rec(i + 1, w + wf, u2, pts + ptsf, ram1 + ramf, dl + dlf)
    rec(0, Fr(0), {x: 0 for x in B2}, [], 0, 0)
    return results
