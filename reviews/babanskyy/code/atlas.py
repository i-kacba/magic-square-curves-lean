"""Independent rebuild of Babanskyy's smooth-support atlas (Theorem main:smoothsupport).

Input: a file of coprime triples a b c (a<=b<c, a+b=c, abc B-smooth) from abc.c.
Steps (exact integer / Fraction arithmetic only):
  1. primitive right triangles with B-smooth area, two independent routes
     (route T2: triples (k,m,m+k) with m-k smooth; route T1: triples
     (k,m-k,m) with m+k smooth) - must agree;
  2. normalised square progressions (d = 4n, n = squarefree part of area);
  3. midpoint test inside every squareclass (full magic <=> s1+s2 = 2 s0);
  4. all (9,7) arrays: three distinct triangles of one class, three choices of
     the centre progression, cleared to primitive integer roots, D4-canonical;
  5. defect eta = |A+P-2E|/|D| and its minimum.
Usage: python3 -I atlas.py B triples.txt [out.json]
"""
import sys, json
from fractions import Fraction
from math import gcd, isqrt
from itertools import combinations

B = int(sys.argv[1])
PRIMES = [p for p in (2, 3, 5, 7, 11, 13, 17, 19) if p <= B]


def smooth(x):
    if x <= 0:
        return False
    for p in PRIMES:
        while x % p == 0:
            x //= p
    return x == 1


def sqf_split(x):
    """x = n*h^2 with n squarefree; x is B-smooth here."""
    n, h = 1, 1
    for p in PRIMES:
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        n *= p ** (e % 2)
        h *= p ** (e // 2)
    assert x == 1
    return n, h


triples = []
with open(sys.argv[2]) as f:
    for line in f:
        a, b, c = map(int, line.split())
        assert 0 < a <= b < c and a + b == c and gcd(a, b) == 1 and smooth(a * b * c)
        triples.append((a, b, c))
assert len(set(triples)) == len(triples)
maxc = max(c for _, _, c in triples)

# Route T2: (k, m, m+k) in A(S) with k<m, m+k odd, m-k smooth.
tri2 = set()
for a, b, c in triples:
    if a < b and c % 2 == 1 and smooth(b - a):
        tri2.add((b, a))  # (m, k)
# Route T1: (min(k,m-k), max(k,m-k), m) in A(S); both splittings; need m+k smooth, m+k odd.
tri1 = set()
for a, b, c in triples:
    m = c
    for k in {a, b}:
        if (m + k) % 2 == 1 and smooth(m + k) and m + k <= 10 ** 30:
            tri1.add((m, k))
# Route T1 also needs (k, m, m+k) to lie below the enumeration bound to be
# complete; route T2 needs (k, m-k, m) likewise; both are guaranteed once the
# triple list is complete (vKM count), since both triples belong to A(S).
assert tri1 == tri2, (len(tri1), len(tri2))
tris = sorted(tri2)

prog = []  # (n, sigma, (m,k), normalised roots)
for m, k in tris:
    assert gcd(m, k) == 1 and (m + k) % 2 == 1 and m > k > 0
    l1, l2, hyp = 2 * m * k, m * m - k * k, m * m + k * k
    A = m * k * (m - k) * (m + k)
    assert 2 * A == l1 * l2
    n, h = sqf_split(A)
    r = Fraction(abs(l1 - l2), h)
    s = Fraction(hyp, h)
    t = Fraction(l1 + l2, h)
    assert s * s - r * r == 4 * n == t * t - s * s
    prog.append((n, s * s, (m, k), (r, s, t)))

classes = {}
for P in prog:
    classes.setdefault(P[0], []).append(P)
for n, L in classes.items():
    assert len({P[1] for P in L}) == len(L)  # distinct centres in a class

pairs = hits = 0
hit_list = []
for n, L in classes.items():
    sig = {P[1] for P in L}
    for P, Q in combinations(L, 2):
        pairs += 1
        mid = (P[1] + Q[1]) / 2
        if mid in sig:
            hits += 1
            hit_list.append((n, P[2], Q[2]))


def d4(M):
    """All eight images of a 3x3 matrix (tuple of 3 tuples) under the dihedral group."""
    out = []
    X = [list(r) for r in M]
    for _ in range(4):
        X = [list(r) for r in zip(*X[::-1])]  # rotate 90
        out.append(tuple(tuple(r) for r in X))
        out.append(tuple(tuple(r) for r in X[::-1]))  # reflect
    return out


def lines(M):
    rows = [sum(r) for r in M]
    cols = [sum(M[i][j] for i in range(3)) for j in range(3)]
    return rows + cols + [M[0][0] + M[1][1] + M[2][2], M[0][2] + M[1][1] + M[2][0]]


arrays = {}
ntriples = rejected = 0
for n, L in classes.items():
    for T in combinations(L, 3):
        ntriples += 1
        entries = [x * x for P in T for x in P[3]]
        if len(set(entries)) != 9 or min(entries) <= 0:
            rejected += 1
            continue
        for ci in range(3):
            Ep = T[ci]
            Ap, Pp = [T[j] for j in range(3) if j != ci]
            # roots in Babanskyy's normal form [[A, P+D, E-D],[P-D, E, A+D],[E+D, A-D, P]], D = 4n > 0
            rA, rP, rE = Ap[3], Pp[3], Ep[3]
            R = [[rA[1], rP[2], rE[0]], [rP[0], rE[1], rA[2]], [rE[2], rA[0], rP[1]]]
            den = 1
            for row in R:
                for x in row:
                    den = den * x.denominator // gcd(den, x.denominator)
            Ri = [[int(x * den) for x in row] for row in R]
            g = 0
            for row in Ri:
                for x in row:
                    g = gcd(g, x)
            Ri = tuple(tuple(x // g for x in row) for row in Ri)
            Mi = tuple(tuple(x * x for x in row) for row in Ri)
            ls = lines(Mi)
            common = ls[0]
            assert sum(1 for v in ls if v == common) == 7 and ls[7] != common, ls
            Dint = Mi[1][2] - Mi[1][1] + 0  # not used; difference checked below
            Dval = Mi[0][1] - Mi[2][2]  # (P+D)-P
            assert Dval > 0 and Mi[2][2] - Mi[1][0] == Dval
            canon = min(d4(Ri))
            eta = Fraction(abs(ls[0] - ls[7]), Dval)
            eta2 = abs(Ap[1] + Pp[1] - 2 * Ep[1]) / (4 * n)
            assert eta == eta2
            key = canon
            assert key not in arrays, "duplicate class"
            arrays[key] = dict(n=n, D=Dval, eta=eta, M=ls[0], F=ls[7], roots=Ri,
                               tri=[Ap[2], Ep[2], Pp[2]])

etamin = min(a['eta'] for a in arrays.values())
argmin = [a for a in arrays.values() if a['eta'] == etamin]
res = dict(B=B, abc=len(triples), maxc=maxc, triangles=len(tris), classes=len(classes),
           pairs=pairs, hits=hits, triples_same_class=ntriples, rejected=rejected,
           arrays_D4=len(arrays), eta_min=str(etamin), eta_min_count=len(argmin),
           eta_min_array=dict(roots=argmin[0]['roots'], D=argmin[0]['D'], M=argmin[0]['M'],
                              F=argmin[0]['F'], n=argmin[0]['n'], tri=argmin[0]['tri']))
print(json.dumps(res, indent=1, default=str))
if len(sys.argv) > 3:
    with open(sys.argv[3], 'w') as f:
        json.dump(dict(summary=res, arrays=[dict(v, roots=v['roots'], eta=str(v['eta'])) for v in arrays.values()],
                       triangles=[dict(m=P[2][0], k=P[2][1], n=P[0], sigma=str(P[1])) for P in prog]),
                  f, default=str)
