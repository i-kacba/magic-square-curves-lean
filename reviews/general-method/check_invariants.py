"""Graphic flats, adjoint dimensions, and the cubic evaluation rank."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb

from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

VERTICES = range(6)
EDGES = tuple(product(range(3), range(3,6)))


def components(vertices, edges):
    blocks = [{v} for v in vertices]
    for v, w in edges:
        a = next(block for block in blocks if v in block)
        b = next(block for block in blocks if w in block)
        if a != b:
            blocks.remove(a)
            blocks.remove(b)
            blocks.append(a | b)
    return blocks


def flats_and_minors():
    incidence = Matrix([[int(v == r)-int(v == s) for v in range(5)] for r,s in EDGES])
    minors = {incidence[list(ids), :].det() for ids in combinations(range(9), 5)}
    assert minors == {-1, 0, 1}

    circuits = []
    for size in (4, 6):
        for ids in combinations(range(9), size):
            es = [EDGES[i] for i in ids]
            vs = Counter(v for e in es for v in e)
            if set(vs.values()) == {2} and len(components(vs, es)) == 1:
                circuits.append(set(ids))
    assert Counter(map(len, circuits)) == {4:9, 6:6}

    dense = []
    for bits in product((False, True), repeat=9):
        ids = {i for i in range(9) if bits[i]}
        blocks = components(VERTICES, (EDGES[i] for i in ids))
        rank = 6 - len(blocks)
        closure = {i for i,(r,s) in enumerate(EDGES) if any(r in b and s in b for b in blocks)}
        if ids != closure or rank not in (2,3,4):
            continue
        joins = (pair for cycle in circuits if cycle <= ids for pair in combinations(cycle, 2))
        if len(components(ids, joins)) == 1:
            dense.append((rank, ids))

    assert Counter(rank for rank,_ in dense) == {3:9, 4:6}
    stars = [{i for i,e in enumerate(EDGES) if v in e} for v in VERTICES]
    points = [ids for rank,ids in dense if rank == 4]
    assert {frozenset(set(range(9)) - ids) for ids in points} == {frozenset(s) for s in stars}
    for _, rectangle in (flat for flat in dense if flat[0] == 3):
        assert sum(rectangle <= point for point in points) == 2
    assert all(sum(rank == 3 and ids <= point for rank,ids in dense) == 3 for point in points)
    return dense, stars


def adjoints(dense):
    square_values = [
        sum(comb(k, s)*comb(s//2-1, 2) for s in range(6,k+1,2))
        for k in (7,8,9)
    ]
    assert square_values == [7,31,111]

    nonzero = Counter()
    for a in product(range(3), repeat=9):
        total = sum(a)
        if total not in (15,18):
            continue
        conditions = [rank for rank,ids in dense if sum(a[i] for i in ids)//3 >= rank]
        if total == 15:
            if not conditions:
                nonzero[sum(x != 0 for x in a)] += 1
        else:
            assert a == (2,)*9 and conditions == [4]*6
            # The star points are the coordinate vectors in Q^6/Q*(1,...,1).
            assert Matrix.eye(5).col_join(Matrix([[-1]*5])).rank() == 5
    assert nonzero == {8:36, 9:78}
    print("square adjoints:", square_values, "cube adjoints:", dict(nonzero), "total", sum(nonzero.values()))


def evaluation(stars):
    monomials = tuple(combinations_with_replacement(range(9), 3))
    assert len(monomials) == 165

    rows = []
    for star in stars:
        for i,j in product(range(3), repeat=2):
            exponents = dict(zip(sorted(star), (0,i,j)))
            value = [((1,0),(0,1),(-1,-1))[sum(exponents[x] for x in monomial) % 3]
                     if set(monomial) <= star else (0,0) for monomial in monomials]
            rows.extend(map(list, zip(*value)))
    # All Galois conjugate points are included, so the two rational coefficient
    # systems are the rational descent of evaluation over Q(omega).
    assert len(rows) == 108
    rank = DomainMatrix.from_Matrix(Matrix(rows)).rank()
    assert rank == 47 and 165-4-rank == 114
    print("cubic evaluation rank:", rank, "at", len(rows)//2, "points")


def main():
    dense, stars = flats_and_minors()
    print("incidence minors and 9 rectangle lines / 6 K23 points checked")
    adjoints(dense)
    evaluation(stars)
    assert 81*81-54*9 == 6075


if __name__ == "__main__":
    main()
