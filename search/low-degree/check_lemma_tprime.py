"""Check Lemma T' of PART3.md (evaluation at a tangency place) against Lemma T on the conic census.

Lemma T': let F = 0 be a plane curve over Q, T a smooth rational point of it where the cell line
l_c is tangent with contact order 2, grad F(T) = mu * l_c, Q any other rational point of l_c, and n
a relation containing c whose other cells do not vanish at T.  Then
    kappa_n = -2 * mu * (Q^T Hess_F(T) Q) * prod_{c' in n, c' != c} l_c'(T)   in Q^*/Q^*2.
For a conic F = X^T M X this must agree with Lemma T: kappa_{c,c'} = 2 l_c^T adj(M) l_c'.

Run: .venv/bin/python -I search/low-degree/check_lemma_tprime.py   (seconds)
"""
import itertools
import json
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


def sqfree(n):
    sign = -1 if n < 0 else 1
    n = abs(n)
    out, p = 1, 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e % 2:
            out *= p
        p += 1
    return sign * out * n


def qclass(q):
    q = Fraction(q)
    return sqfree(q.numerator * q.denominator)


def mat(M):
    return [[Fraction(M[3 * i + j]) for j in range(3)] for i in range(3)]


def mv(M, v):
    return [sum(M[i][j] * v[j] for j in range(3)) for i in range(3)]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def adj(M):
    return [[(M[(j + 1) % 3][(i + 1) % 3] * M[(j + 2) % 3][(i + 2) % 3]
              - M[(j + 1) % 3][(i + 2) % 3] * M[(j + 2) % 3][(i + 1) % 3]) for j in range(3)] for i in range(3)]


def main():
    d = json.load(open(os.path.join(HERE, 'census_conics.json')))
    checked = bad = 0
    for rec in d['records']:
        if 'k' not in rec:
            continue
        M = mat(rec['curve']['matrix'])
        N = adj(M)
        tang = [tuple(c) for c in rec['curve']['tangent_cells'] if tuple(c) in {tuple(x) for x in rec['cells']}]
        for c, c2 in itertools.permutations(tang, 2):
            lc = [Fraction(1), Fraction(c[0]), Fraction(c[1])]
            lc2 = [Fraction(1), Fraction(c2[0]), Fraction(c2[1])]
            T = mv(N, lc)                      # tangency point (pole of the tangent line)
            grad = [2 * x for x in mv(M, T)]   # grad F(T) = 2 M T = mu * l_c
            k = next(i for i in range(3) if lc[i] != 0)
            mu = grad[k] / lc[k]
            assert all(grad[i] == mu * lc[i] for i in range(3))
            # another point Q of l_c: kernel vector different from T
            for Q in ([lc[1], -lc[0], 0], [lc[2], 0, -lc[0]], [0, lc[2], -lc[1]]):
                if any(Q) and any(Q[i] * T[j] != Q[j] * T[i] for i in range(3) for j in range(3)):
                    break
            H = [[2 * M[i][j] for j in range(3)] for i in range(3)]
            tprime = qclass(-2 * mu * dot(Q, mv(H, Q)) * dot(lc2, T))
            lemmaT = qclass(2 * dot(lc, mv(N, lc2)))
            checked += 1
            if tprime != lemmaT:
                bad += 1
                print('MISMATCH', rec['curve']['equation'], c, c2, tprime, lemmaT)
    print('tangent pairs checked:', checked, 'mismatches:', bad)


if __name__ == '__main__':
    main()
