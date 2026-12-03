"""Recompute the split-curve rank certificates (Sage Python)."""
from ast import literal_eval
from collections import Counter
from itertools import combinations, product
from json import loads
from math import gcd
from pathlib import Path

from sage.all import QQ, QQbar, ZZ, PolynomialRing, matrix, prod, vector

DIR = Path("surfaces/picard")
R = PolynomialRing(QQ, names=("m", "S", "D"))
U = PolynomialRing(QQ, "t")
V = PolynomialRing(QQbar, "t")
t = U.gen()
GRID = list(product((-1, 0, 1), repeat=2))
FORMS = [vector(QQ, [1, i, j]) for i, j in GRID]
COORDS = [vector(QQ, row) for row in matrix.identity(QQ, 3).rows()]


def read(name):
    return loads((DIR/(name+".json")).read_text())


def normalise(point):
    point = tuple(map(int, point))
    scale = gcd(*point) * (1 if next(v for v in point if v) > 0 else -1)
    return tuple(v//scale for v in point)


def crossings(cells):
    out = {}
    for a, b in combinations(cells, 2):
        p = normalise(FORMS[a].cross_product(FORMS[b]))
        out.setdefault(p, set()).update((a, b))
    return out


class Curve:
    def __init__(self, record, cells, cross):
        self.eq = record["eq"]
        self.f = R(self.eq)
        self.e = self.f.total_degree()
        if self.e == 1:
            linear = vector(QQ, self.f.gradient())
            pivot = next(i for i, v in enumerate(linear) if v)
            j, k = [i for i in range(3) if i != pivot]
            A = COORDS[j] - (linear[j]/linear[pivot])*COORDS[pivot]
            B = COORDS[k] - (linear[k]/linear[pivot])*COORDS[pivot]
            self.phi = tuple(A+t*B)
            self.projection = (COORDS[j], COORDS[k])
        else:
            hessian = matrix(QQ, [[self.f.derivative(a).derivative(b) for b in R.gens()]
                                  for a in R.gens()])
            assert self.e == 2 and hessian.det()
            centre = next(point for point in sorted(crossings(range(9)), reverse=True) if self.f(*point) == 0)
            P = vector(QQ, centre)
            A, B = next((A, B) for A, B in combinations(COORDS, 2) if matrix([P, A, B]).det())
            direction = A+t*B
            linear = self.tangent(P).dot_product(direction)
            quadratic = self.f(*direction)
            self.phi = tuple(quadratic*P - linear*direction)
            self.projection = matrix([P, A, B]).inverse().columns()[1:]
            self.origin_parameter = -linear[0]/linear[1] if linear[1] else None
        self.inf = [f[self.e] for f in self.phi]
        assert any(self.inf) and all(f in U for f in self.phi)
        assert not self.f(*self.phi) and self.phi[0].gcd(self.phi[1]).gcd(self.phi[2]).degree() == 0

        Fs = [sum(v*f for v, f in zip(FORMS[a], self.phi)) for a in cells]
        assert all(Fs)
        polynomial = prod(Fs)
        assert polynomial.degree() % 2 == 0 and all(e % 2 == 0 for _, e in polynomial.factor())
        c = polynomial.leading_coefficient()
        g = prod(f.monic()**(e//2) for f, e in polynomial.factor())
        assert c*g*g == polynomial
        assert ZZ(c.numerator()*c.denominator()).squarefree_part() == record["sqrt_field"]
        self.root = V(g)*QQbar(c).sqrt()
        self.centres = set()
        for p, lines in cross.items():
            if self.f(*p) != 0:
                continue
            tangent = self.tangent(p)
            hits = [a for a in lines if tangent.cross_product(FORMS[a]).is_zero()]
            if len(lines) == 2:
                assert not hits
                self.centres.add(("F", p))
            else:
                assert len(lines) == 3 and len(hits) == 1
                self.centres.update((("Fp", p), ("Fpa", p, hits[0])))

    def tangent(self, point):
        return vector([f(*point) for f in self.f.gradient()])

    def image(self, parameter):
        return vector(QQbar, self.inf if parameter is None else [f(parameter) for f in self.phi])

    def sheet(self, point):
        a, b = [v.dot_product(point) for v in self.projection]
        par = b/a if a else (None if b else self.origin_parameter)
        image = self.image(par)
        root = self.root[3*self.e] if par is None else self.root(par)
        pivot = next(i for i, v in enumerate(point) if v)
        scale = image[pivot]/point[pivot]
        assert scale and image == scale*point
        return root/scale**3


def delta_pair(C, D, cells):
    f = V(D.f(*C.phi))
    assert f
    roots = f.roots()
    if C.e*D.e > f.degree():
        roots.append((None, C.e*D.e-f.degree()))
    total = 0
    flagged = False
    for t0, mult in roots:
        point = C.image(t0)
        n = sum(FORMS[a].dot_product(point) == 0 for a in cells)
        if n == 0:
            ratio = C.sheet(point)/D.sheet(point)
            assert ratio in (1, -1)
            total += 2*mult*(1 if ratio == 1 else -1)
        elif n == 1 or C.tangent(point).cross_product(D.tangent(point)).is_zero():
            flagged = True
    return total, flagged


def align(actual, recorded):
    """Match the two arbitrary choices of sheet on each curve."""
    n = actual.nrows()
    signs = {}
    for i in range(n):
        if i in signs:
            continue
        signs[i] = 1
        pending = [i]
        while pending:
            a = pending.pop()
            for b in range(n):
                u, v = actual[a,b], recorded[a,b]
                assert abs(u) == abs(v), (a, b, u, v)
                if u:
                    s = signs[a]*v/u
                    if b in signs:
                        assert signs[b] == s
                    else:
                        signs[b] = s
                        pending.append(b)
    return [signs[i] for i in range(n)]


def full_gram(C, basis, delta, cross, expected):
    generators = expected["generators"]
    n0 = 1 + sum(1 if len(v) == 2 else 4 for v in cross.values())
    exceptional = [literal_eval(g) for g in generators[1:n0]]
    exp = set()
    for p, lines in cross.items():
        if len(lines) == 2:
            exp.add(("F", p))
        else:
            exp.add(("Fp", p))
            exp.update(("Fpa", p, a) for a in lines)
    assert len(exceptional) == len(exp) and set(exceptional) == exp
    assert generators[n0:] == [str(C[i].f) + " (+ sheet)" for i in basis]
    M = matrix(QQ, n0+len(basis))
    M[0,0] = 2
    for i, row in enumerate(exceptional, 1):
        M[i,i] = -2
        if row[0] == "Fpa":
            j = 1+exceptional.index(("Fp", row[1]))
            M[i,j] = M[j,i] = 1
    for k, a in enumerate(basis, n0):
        c = C[a]
        M[k,k] = -2
        M[k,0] = M[0,k] = c.e
        for j, row in enumerate(exceptional, 1):
            if row in c.centres and row[0] != "Fp":
                M[k,j] = M[j,k] = 1
        for l, b in enumerate(basis, n0):
            if l <= k:
                continue
            d = C[b]
            base = c.e*d.e - len(c.centres & d.centres)
            M[k,l] = M[l,k] = (2*base+delta[a,b])/4
    assert M == matrix(QQ, expected["gram_generators"])
    assert M.rank() == expected["rank"] and M.det() == ZZ(expected["disc"])
    return M


def main():
    records = read("split_curves")
    lattices = read("split_lattice")
    full = read("k3_lattices")
    counts = Counter()
    for lab, data in records.items():
        cells = data["cells"]
        cross = crossings(cells)
        C = [Curve(r, cells, cross) for r in data["curves"]]
        counts.update(c.e for c in C)
        A = matrix(QQ, len(C))
        flags = set()
        for a, c in enumerate(C):
            A[a,a] = -2*(c.e**2-len(c.centres)+4)
            for b in range(a+1, len(C)):
                value, flagged = delta_pair(c, C[b], cells)
                A[a,b] = A[b,a] = value
                if flagged:
                    flags.add((a,b))
        row = lattices[lab]
        B = matrix(QQ, row["gram"])
        s = align(A, B)
        assert not flags.symmetric_difference((a,b) for a,b,*_ in row.get("flags", []))
        assert not any(a in row.get("basis", []) and b in row.get("basis", []) for a,b in flags)
        certified = row.get("certified_rows", [])
        r = A.matrix_from_rows_and_columns(certified, certified).rank()
        assert r == row["rank"]
        basis = row.get("basis", [])
        assert len(basis) == r
        M = full_gram(C, basis, B, cross, full[lab])
        print(full[lab]["name"], len(C), len(flags), r, M.rank(), M.det(), flush=True)
    print("line/conic split records", counts, flush=True)


if __name__ == "__main__":
    main()
