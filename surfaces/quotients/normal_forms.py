"""Normal forms of the degree-four seven-line K3 quotients (r = 4) of the seven-square
configurations (PART3.md, section 4; the 7b case is PART2.md, Proposition 12).

For a quotient with Q4 points P1 (cell lines a1, a2, M) and P2 (b1, b2, M) put
    pt(P, Q) = (a1 - P a2) x (b1 - Q b2),
so P = a1/a2 and Q = b1/b2 at pt.  Every cell is a bilinear form in (P, Q), and the seven
cells are one common factor times squares iff the six products c * a2 (c != a2) are
squares.  Equivalently (same group of square classes, checked by GF(2) elimination)
the six products a1 a2, b1 b2, M a2, M b2, c1 a2 M b2, c2 a2 M b2 are squares; their
square-free parts are k1 P, k2 Q, k3 (P - P_M), k4 (Q - Q_M), k5 c1, k6 c2 for the two
cells c1, c2 not through P1, P2 (bilinear in P, Q).
With P = k1 p^2, Q = k2 q^2 the two conditions on c1, c2 define the K3 quotient Y and the
two linear conditions are the remaining square roots g1, g2 (Proposition 11).

Run:  python normal_forms.py [7a ... 7h | all]
"""
import json
import os
import sys

import sympy as sp

from arrangement import CELLS, bits, cellname, cross, form
from sevenline_k3 import named_A, quotient_rows, special_points

# Picard numbers of the six-square K3 surfaces (refereed, reviews/picard-k3); rho of a
# degree-four seven-line K3 quotient equals rho of the six-square K3 of its |T| = 6 character.
RHO6 = {'6a': 20, '6c': 20, '6d': 20, '6k': 20, '6o': 20, '6p': 20, '6b': 19, '6f': 19, '6h': 19,
        '6i': 19, '6j': 19, '6l': 19, '6m': 19, '6e': 18, '6g': 18, '6n': 18}


def six_names():
    import json, os
    from arrangement import IDX
    conf = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'invariants',
                                       'configurations.json')))
    out = {}
    for c in conf['configurations']:
        for orb in c['orbit']:
            out[sum(1 << IDX[tuple(x)] for x in orb)] = c['name']
    return out

P, Q = sp.symbols('P Q')


def odd_part(expr):
    """square-free part of a polynomial in Q[P, Q]: (constant class, tuple of factors)."""
    c, facs = sp.factor_list(sp.expand(expr), P, Q)
    c = sp.Rational(c)
    n = abs(c.p * c.q)
    sqf = 1
    for pr, e in sp.factorint(n).items():
        if e % 2:
            sqf *= pr
    sign = -1 if c < 0 else 1
    polys = []
    for f, e in facs:
        f = sp.Poly(f, P, Q)
        lc = f.LC()
        if lc < 0:
            f = -f
            if e % 2:
                sign = -sign
        if e % 2:
            polys.append(f.as_expr())
    return sign * sqf, tuple(sorted(polys, key=sp.default_sort_key))


def reduce_basis(classes):
    """GF(2) basis of the span of square classes (const, polys), lowest total degree first."""
    gens = []
    for cl in classes:
        const, polys = cl
        if const == 1 and not polys:
            continue
        gens.append(cl)
    atoms = sorted({f for _, ps in gens for f in ps}, key=sp.default_sort_key)
    primes = sorted({p for c, _ in gens for p in sp.factorint(abs(c))})

    def vec(cl):
        c, ps = cl
        return tuple([1 if c < 0 else 0] + [sp.factorint(abs(c)).get(p, 0) % 2 for p in primes] +
                     [1 if f in ps else 0 for f in atoms])

    def deg(cl):
        return sum(sp.Poly(f, P, Q).total_degree() for f in cl[1])

    basis, rows = [], []
    for cl in sorted(gens, key=lambda cl: (deg(cl), len(str(cl)))):
        v = list(vec(cl))
        for r in rows:
            piv = next(i for i, x in enumerate(r) if x)
            if v[piv]:
                v = [(x + y) % 2 for x, y in zip(v, r)]
        if any(v):
            rows.append(v)
            basis.append(cl)
    return basis


def show(cl):
    c, ps = cl
    body = ' * '.join(f'({sp.expand(f)})' for f in ps) if ps else '1'
    return f'{c} * {body}' if c != 1 else body


def normal_form(A, row):
    r, inv, q, Mcell, thru, rest, W = row
    a = [c for c in thru[q[0]] if c != Mcell]
    b = [c for c in thru[q[1]] if c != Mcell]
    l1 = [x - P * y for x, y in zip(form(a[0]), form(a[1]))]
    l2 = [x - Q * y for x, y in zip(form(b[0]), form(b[1]))]
    pt = cross(l1, l2)
    cells = {c: sp.expand(sum(x * y for x, y in zip(form(c), pt))) for c in bits(A)}
    rest = [c for c in bits(A) if c not in a + b + [Mcell]]
    M, a1, a2, b1, b2 = (cells[x] for x in (Mcell, a[0], a[1], b[0], b[1]))
    conds = [odd_part(a1 * a2), odd_part(b1 * b2), odd_part(M * a2), odd_part(M * b2)] + \
            [odd_part(cells[c] * a2 * M * b2) for c in rest]
    # the products span the same group as all c * a2 (checked):
    assert len(reduce_basis(conds)) == len(reduce_basis([odd_part(cells[c] * a2) for c in bits(A) if c != a[1]]))
    return a, b, cells, conds


def v2(n, cap):
    """2-adic valuation of the integer n, or None if n = 0 mod 2^cap (not determined)."""
    if n % (1 << cap) == 0:
        return None
    v = 0
    while n % 2 == 0:
        n //= 2; v += 1
    return v


def disc2(a, b, kmax=8):
    """The 2-adic disc of Theorem L in the coordinates P = 1 + 8x, Q = 1 + 8y (x, y in Z_2; every
    point of the disc has P, Q in 1 + 8Z_2): the classes (x, y) mod 2^k all of whose points satisfy
    S/m, D/m in 8Z_2 for (m:S:D) = (a1 - P a2) x (b1 - Q b2).  Returns (k, inside classes)."""
    def ptv(P_, Q_):
        l1 = [x - P_ * y for x, y in zip(form(a[0]), form(a[1]))]
        l2 = [x - Q_ * y for x, y in zip(form(b[0]), form(b[1]))]
        return cross(l1, l2)
    for k in range(0, kmax + 1):
        inside, undecided = [], 0
        for x in range(1 << k):
            for y in range(1 << k):
                m_, S_, D_ = ptv(1 + 8 * x, 1 + 8 * y)    # known modulo 2^(k+3)
                cap = k + 3
                vm, vS, vD = v2(m_, cap), v2(S_, cap), v2(D_, cap)
                if vm is None:
                    undecided += 1; continue
                ok = True
                for vX in (vS, vD):
                    if vX is None:
                        if cap - vm < 3: ok = None
                    elif vX - vm < 3:
                        ok = False
                    if ok is False: break
                if ok is None: undecided += 1
                elif ok: inside.append((x, y))
        if undecided == 0:
            return k, inside
    return None, None


def main(names):
    records = []
    for nm in names:
        A = named_A(nm)
        rows = [row for row in quotient_rows(A) if row[0] == 4]
        print(f'== {nm}: {len(rows)} degree-four seven-line K3 quotient(s) up to Stab(A)')
        for row in rows:
            r, inv, q, Mcell, thru, rest, W = row
            if len(q) != 2:
                print(f'   Q4 points {q} on M = {cellname(Mcell)}: three triples through one cell line;'
                      f' normal form taken at the first two')
            a, b, cells, basis = normal_form(A, row)
            sixes = [six_names()[T] for T in W if bin(T).count('1') == 6]
            ram = special_points(W, A)
            print(f'   ramification of X_A -> Y only over Q4 crossings: {all(t == "Q4" for _, _, t in ram)} '
                  f'({len(ram)} crossings); |T| = 6 characters in W: {sixes}'
                  + (f' -> rho(Y) = {RHO6[sixes[0]]}' if len(sixes) == 1 else ''))
            print(f'   M = {cellname(Mcell)}; P = {cellname(a[0])}/{cellname(a[1])}, Q = {cellname(b[0])}/{cellname(b[1])};'
                  f' singularities {inv["sings"]}')
            for c in bits(A):
                print(f'      {cellname(c):>7} = {sp.factor(cells[c])}')
            print(f'   square conditions: ' + ';  '.join(show(cl) for cl in basis))
            k2, ins = disc2(a, b)
            print(f'   2-adic disc (P = 1 + 8x, Q = 1 + 8y): classes (x, y) mod 2^{k2}: '
                  + ('all' if len(ins) == 4 ** k2 else str(ins)) + '; 3-adic disc: P, Q in 1 + 3Z_3')
            records.append({'disc2': [k2, ins],
                'config': nm, 'M': list(CELLS[Mcell]), 'a': [list(CELLS[c]) for c in a],
                'b': [list(CELLS[c]) for c in b],
                'rest': [list(CELLS[c]) for c in bits(A) if c not in a + b + [Mcell]],
                'q4': [list(x) for x in q],
                'conditions': [[int(k), [str(f) for f in fs]] for k, fs in basis],
                'six': sixes, 'rho': RHO6[sixes[0]] if len(sixes) == 1 else None})
    if len(names) == 8:
        json.dump(records, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'normal_forms.json'), 'w'),
                  indent=1)


if __name__ == '__main__':
    arg = sys.argv[1] if len(sys.argv) > 1 else 'all'
    main(['7a', '7b', '7c', '7d', '7e', '7f', '7g', '7h'] if arg == 'all' else arg.split(','))
