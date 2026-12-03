"""Geometric branch data from intersections, without curve parametrizations."""

from itertools import product

from sage.all import QQbar, PolynomialRing, matrix, vector

K = QQbar
R = PolynomialRing(K, "m,S,D")
m, S, D = R.gens()
t = PolynomialRing(K, "t").gen()
root3 = K(3).sqrt()
CELLS = list(product((-1,0,1), repeat=2))
POINTS = [(0,1,0), (0,0,1), (0,1,-1), (0,1,1),
          (1,1,0), (1,-1,0), (1,0,1), (1,0,-1)]
NAMES = ["A1","A2","B1","B2","O1","O2","O3","O4"]


def line_basis(L):
    return matrix(K, [L]).right_kernel().basis()


def normal(P):
    return tuple(P / next(c for c in P if c))


def intersection_places(F, L, d):
    A, B = line_basis(L)
    if d == 1:
        coeff = vector(K, [F.monomial_coefficient(v) for v in (m,S,D)])
        P = coeff.dot_product(B)*A-coeff.dot_product(A)*B
        return [(normal(P),1)] if P else []
    f = sum(c*product_term(key, A, B) for key,c in F.dict().items())
    assert f
    places = [(normal(A+value*B), order) for value, order in f.roots()]
    if f.degree() < d:
        places.append((normal(B), d-int(f.degree())))
    assert sum(e for _,e in places) == d
    return places


def product_term(exponents, A, B):
    out = t.parent().one()
    for k,i in enumerate(exponents):
        out *= (A[k]+t*B[k])**i
    return out


def ranks(F, cells):
    d = F.total_degree()
    fibre = {}
    kept = [L for L in cells if d!=1 or intersection_places(F, L, d)]
    for i, L in enumerate(kept):
        for place, e in intersection_places(F, L, d):
            fibre[place] = fibre.get(place, 0) ^ ((e%2) << i)
    all_cells = (1 << len(kept))-1
    rows = {0}
    branch = [v for v in fibre.values() if v not in (0,all_cells)]
    for v in branch:
        if v & 1:
            v ^= all_cells
        rows |= {w ^ v for w in rows}
    degree = len(rows)
    rank = degree.bit_length()-1
    assert degree == 2**rank
    genus = 1+degree*(len(branch)-4)//4
    assert degree*(len(branch)-4) % 4 == 0
    return len(branch), rank, genus, 2**(len(kept)-1-rank)


def main():
    cases = [
        ("m",m,(3,2,0,8),(4,3,1,16),["A1","A2","B1","B2"]),
        ("S",S,(3,2,0,16),(3,2,0,64),["A2","O3","O4"]),
        ("D",D,(3,2,0,16),(3,2,0,64),["A1","O1","O2"]),
        ("S+D",S+D,(3,2,0,16),(5,4,5,16),["B1"]),
        ("Delta",4*(S*S+S*D+D*D)-3*m*m,(2,1,0,32),(6,3,5,32),[]),
    ]
    for label, c0, c1, points in [
        ("A",2*m*m-2*S*D,m*(S-D),["A1","A2"]),
        ("B",2*m*m+2*S*(S+D),m*(2*S+D),["A2","B1"]),
        ("C",2*m*m+2*D*(S+D),m*(S+2*D),["A1","B1"]),
    ]:
        for sign in (-1,1):
            cases.append((f"{label}{sign:+}",c0-sign*root3*c1,(4,3,1,8),(8,5,33,8),points))
    for mirror in (1,-1):
        cells9 = [(1,i,j) for i,j in CELLS]
        cells7 = [(1,i,j) for i,j in CELLS if i*j != -mirror]
        for name,F,expected7,expected9,P in cases:
            f = R(F(m,S,mirror*D))
            if f.total_degree() == 2:
                # The symmetric Hessian matrix is nonsingular, so the conic is smooth.
                assert matrix(K,[[f.derivative(v).derivative(w).constant_coefficient()
                                  for v in (m,S,D)] for w in (m,S,D)]).det()
            got7, got9 = ranks(f, cells7), ranks(f,cells9)
            actual_points = [label for label,V in zip(NAMES,POINTS) if not f(*V)]
            expected_points = [label for label,(v0,v1,v2) in zip(NAMES,POINTS)
                               if not F(v0,v1,mirror*v2)]
            if mirror == 1:
                assert actual_points == P, (name,actual_points,P)
            assert actual_points == expected_points
            print(mirror, name, got7, got9, actual_points)
            assert (got7,got9)==(expected7,expected9)


if __name__ == "__main__":
    main()
