"""Independent Frobenius certificates for the elliptic quotients of the eight-line double planes.

Referee script. Run with Sage's Python from the repository root:

    sage-python reviews/nine-picard/check_traces.py

Field arithmetic comes from Sage's GF(q) (Conway polynomials), not from the subject's tables.
Each Weierstrass cubic is evaluated literally from its coefficients a2, a4, a6 in F_q; no
factorised shortcut is used. The fibre at infinity uses the chart s = 1/t, x = X/t^(2 chi).
The eight-line plane sums are recounted directly over P^2(F_q) for small q.
"""

import json
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np
from sage.all import GF, QQ, ZZ, PolynomialRing, factor

R = PolynomialRing(QQ, 's')
s = R.gen()
X = PolynomialRing(R, 'x').gen()


def models():
    """(cubic in x over Q[s], chi) for every elliptic quotient, rebuilt from the quotient equations."""
    out = {}
    for name, a, H in (('8a', 1, 1 - s), ('8b', 2, 1 - s), ('8c', 1, 1 - s**2)):
        A, C = (a + s)**2, (a - s)**2
        out[name + '+'] = ((X + H) * (X + H * A) * (X + H * C), 2)
        if name != '8c':
            out[name + '-'] = ((X - H * A * C) * (X - H * A) * (X - H * C), 3)
    d, Rr = s * (1 - s), (1 - s)**2
    out['8c0'] = ((X - d * Rr) * (X**2 - 2 * d * (1 + s) * X + d * d * Rr), 2)
    return out


def coefficient_lists(cubic, chi):
    """Return integer coefficient lists of a2, a4, a6 in s, and their values at infinity."""
    coeffs = cubic.list()
    assert coeffs[3] == 1
    a6, a4, a2 = coeffs[0], coeffs[1], coeffs[2]
    infinity = []
    for k, a in ((2, a2), (4, a4), (6, a6)):
        assert a.degree() <= k * chi, (k, a)
        infinity.append(a[k * chi])
    return (a2, a4, a6), infinity


class Field:
    def __init__(self, q):
        self.q = q
        self.F = GF(q, 'g')
        elems = list(self.F)
        self.index = {e: i for i, e in enumerate(elems)}
        self.elems = elems
        n = q
        self.add = np.zeros((n, n), dtype=np.int32)
        for i, e in enumerate(elems):
            self.add[i] = [self.index[e + f] for f in elems]
        g = self.F.multiplicative_generator()
        self.log = np.full(n, -1, dtype=np.int64)
        self.exp = np.zeros(n - 1, dtype=np.int32)
        value = self.F(1)
        for k in range(n - 1):
            self.exp[k] = self.index[value]
            self.log[self.index[value]] = k
            value *= g
        self.chi = np.zeros(n, dtype=np.int64)
        nz = self.log >= 0
        self.chi[nz] = np.where(self.log[nz] % 2 == 0, 1, -1)
        self.zero = self.index[self.F(0)]

    def mul(self, a, b):
        a = np.asarray(a)
        b = np.asarray(b)
        la, lb = self.log[a], self.log[b]
        out = self.exp[(la + lb) % (self.q - 1)]
        return np.where((la < 0) | (lb < 0), self.zero, out)

    def const(self, value):
        return self.index[self.F(value)]


def elliptic_trace(field, cubic, chi):
    (a2, a4, a6), infinity = coefficient_lists(cubic, chi)
    F = field.F
    xs = np.arange(field.q)
    x2 = field.mul(xs, xs)
    x3 = field.mul(x2, xs)

    def fibre_sum(c2, c4, c6):
        i2, i4, i6 = (field.index[F(c)] for c in (c2, c4, c6))
        t = field.add[x3, field.mul(np.full_like(xs, i2), x2)]
        t = field.add[t, field.mul(np.full_like(xs, i4), xs)]
        t = field.add[t, np.full_like(xs, i6)]
        return int(field.chi[t].sum())

    total = 0
    pa2, pa4, pa6 = (a.change_ring(F) for a in (a2, a4, a6))
    for e in field.elems:
        total += fibre_sum(pa2(e), pa4(e), pa6(e))
    total += fibre_sum(*infinity)
    return total


EIGHT = {
    '8a': [(i, j) for i, j in product((-1, 0, 1), repeat=2) if (i, j) != (1, 0)],
    '8b': [(i, j) for i, j in product((-1, 0, 1), repeat=2) if (i, j) != (1, 1)],
    '8c': [(i, j) for i, j in product((-1, 0, 1), repeat=2) if (i, j) != (0, 0)],
}


def plane_trace(field, cells):
    """sum over P^2(F_q) of chi(prod (m + iS + jD))."""
    F = field.F
    q = field.q
    one = field.const(1)
    allel = np.arange(q)
    total = 0
    # points (1:S:D)
    for S in range(q):
        S_arr = np.full(q, S)
        value = np.full(q, one)
        for i, j in cells:
            term = field.add[np.full(q, one), field.mul(np.full(q, field.const(i)), S_arr)]
            term = field.add[term, field.mul(np.full(q, field.const(j)), allel)]
            value = field.mul(value, term)
        total += int(field.chi[value].sum())
    # points (0:1:D)
    value = np.full(q, one)
    for i, j in cells:
        term = field.add[np.full(q, field.const(i)), field.mul(np.full(q, field.const(j)), allel)]
        value = field.mul(value, term)
    total += int(field.chi[value].sum())
    # point (0:0:1)
    prod_j = 1
    for i, j in cells:
        prod_j *= j
    total += int(field.chi[field.const(prod_j)])
    return total


def newton(p, traces, dim):
    """All reciprocal monic polynomials of degree dim matching the normalised power sums."""
    sums = [Fraction(t, p**r) for r, t in enumerate(traces, 1)]
    e = [Fraction(1)]
    for k in range(1, len(sums) + 1):
        e.append(sum((-1)**(i - 1) * e[k - i] * sums[i - 1] for i in range(1, k + 1)) / k)
    # char poly coefficients c_k = (-1)^k e_k of t^(dim-k)
    c = [(-1)**k * e[k] for k in range(len(e))]
    out = []
    for sign in (1, -1):
        full = {}
        ok = True
        for k, v in enumerate(c):
            full[k] = v
        for k, v in enumerate(c):
            other = dim - k
            want = sign * v
            if other in full and full[other] != want:
                ok = False
                break
            full[other] = want
        if ok and len(full) == dim + 1:
            out.append([full[k] for k in range(dim + 1)])
    return out


def analyse(p, traces, dim):
    T = PolynomialRing(QQ, 't')
    t = T.gen()
    cands = newton(p, traces, dim)
    results = []
    for coeffs in cands:
        poly = sum(QQ(c) * t**(dim - k) for k, c in enumerate(coeffs))
        noncyc = T(1)
        for f, m in poly.factor():
            fz = f.monic()
            if fz.is_cyclotomic() if all(c in ZZ for c in fz.list()) else False:
                continue
            assert not all(c in ZZ for c in fz.list()), f
            noncyc *= fz**m
        val = noncyc(1) * noncyc(-1)
        sq = ZZ(val.numerator() * val.denominator()).squarefree_part()
        results.append((poly.factor(), noncyc.degree(), abs(sq)))
    return results


DIM = {'8a+': 4, '8a-': 5, '8b+': 4, '8b-': 6, '8c+': 5, '8c0': 2}


def main():
    plan = {7: 3, 11: 3, 13: 3, 19: 2}
    plane_plan = {5: 3, 7: 3, 11: 2, 13: 2}
    if len(sys.argv) > 2:  # e.g. "5:3" -- elliptic counts only, for an extra prime
        p, r = map(int, sys.argv[2].split(':'))
        plan, plane_plan = {p: r}, {}
    M = models()
    out = {'elliptic': {}, 'plane': {}}
    for p, rmax in plan.items():
        rows = []
        for r in range(1, rmax + 1):
            field = Field(p**r)
            row = {name: elliptic_trace(field, cubic, chi) for name, (cubic, chi) in M.items()}
            rows.append(row)
            print(p, r, row, flush=True)
        out['elliptic'][p] = rows
        for name in M:
            traces = [row[name] for row in rows]
            for fac, deg, sq in analyse(p, traces, DIM[name]):
                print('  ', name, p, traces, 'candidate', fac, 'noncyclotomic degree', deg, 'F(1)F(-1) class', sq)
    for p, rmax in plane_plan.items():
        rows = []
        for r in range(1, rmax + 1):
            field = Field(p**r)
            rows.append([plane_trace(field, EIGHT[n]) for n in ('8a', '8b', '8c')])
            print('plane', p, r, rows[-1], flush=True)
        out['plane'][p] = rows
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if target:
        target.write_text(json.dumps(out, indent=1, default=str) + '\n')


if __name__ == '__main__':
    main()
