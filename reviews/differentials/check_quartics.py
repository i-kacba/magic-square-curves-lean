"""Verify the quartics, the 8a resultant, and the genera of its line lifts."""

import json
from math import gcd

import sympy as sp
from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

from check_ranks import GRID, ROOT, cell, collinear, cross

INPUT = ROOT/"surfaces/differentials/data"
R = fmpz_mpoly_ctx.get(("x0","x1","x2","w0","w1","w2"))
X = R.gens()[:3]
W = R.gens()[3:]
f,s,u,v,_,_ = R.gens()
ONE = R.constant(1)
ZERO = R.constant(0)


def chart(rows, forms):
    adj = [cross(rows[i],rows[j]) for i,j in ((1,2),(2,0),(0,1))]
    assert sum(a*b for a,b in zip(adj[0],rows[0]))
    x = tuple(sum(adj[i][j]*forms[i] for i in range(3)) for j in range(3))
    dx = tuple(h.derivative(0)*u+h.derivative(1)*v for h in x)
    return x+cross(x,dx)


def line_chart(c):
    i,j = c
    sign = -1 if i != 0 else 1
    return chart(((0,0,1),cell(c),(0,sign,0)),(ONE,f,s))


def check_forms(A,numerators):
    for c in A:
        for N in numerators:
            assert all(2*i+j >= 4 for i,_,j,_,_,_ in N.compose(*line_chart(c)).to_dict())
    pole_data = []
    leading = []
    for triple in collinear(A):
        P, _, Q = triple
        L = next(c for c in A if c not in triple)
        forms = [N.compose(*chart((cell(L),cell(P),cell(Q)),(ONE,f*f,f*f*s))).to_dict()
                 for N in numerators]
        orders = tuple(min(k[0] for k in co)-12 for co in forms)
        keys = set().union(*(co.keys() for co in forms))
        leading.extend([[int(co.get(k,0)) for co in forms] for k in keys if k[0] == 10])
        pole_data.append(orders)
    if leading:
        assert fmpz_mat(leading).rank() == len(numerators)
    return sorted(pole_data)


def load_forms(name):
    data = json.loads((INPUT/f"offnode_{name}_m4.json").read_text())
    symbols = sp.symbols(R.names())
    return [R.from_dict({k:int(c) for k,c in sp.Poly(sp.sympify(s["N"]),*symbols).terms()})
            for s in data["solutions"]]


def exact_carlson():
    x0,x1,x2 = X
    w0,w1,w2 = W
    A = w1*(w1*w1-w0*w0)
    B = w2*(w2*w2-w0*w0)
    ga,gb = ([h.derivative(i) for i in (3,4,5)] for h in (A,B))
    N3 = sum(x*y for x,y in zip(X,cross(ga,gb)))
    paper = (x0*x0*w0**4-x1*x1*w1**4-x2*x2*w2**4
             -3*(x1*x1+x2*x2)*w1*w1*w2*w2
             -4*x1*x2*w1*w2*(w1*w1+w2*w2)+3*x0*x0*w1*w1*w2*w2)
    relation = sum(x*y for x,y in zip(X,W))
    assert (3*paper-x0*N3) % relation == 0
    N = N3
    for c in GRID:
        assert any(k[0] == 0 for k in N3.compose(*line_chart(c)).to_dict())
        N *= sum(a*x for a,x in zip(cell(c),X))
    assert check_forms(GRID,[N]) == [(0,)]*8
    print("Carlson quartic: exact congruence, nine simple poles, regular on the resolution")


def univariate(poly,a):
    coeffs = {}
    for (i,j,*rest), n in poly.to_dict().items():
        assert not any(rest)
        coeffs[j] = coeffs.get(j,0)+int(n)*a**i
    return fmpz_poly([coeffs.get(j,0) for j in range(max(coeffs,default=0)+1)])


def resultant_check(numerators):
    a,b,p,q = f,s,u,v
    G = [N.compose(ONE,a,b,a*p-b*q,-p,q) for N in numerators]
    h = a+1
    assert G[0].gcd(G[1]) == h
    G = [g//h for g in G]
    g = [g.compose(a,b,p,ONE,ZERO,ZERO) for g in G]
    assert all(max(k[2] for k in z.to_dict()) == 4 for z in g)
    res = g[0].resultant(g[1],2)
    linear = (b-1,b+1,a-b-1,a-b+1,a+b-1,a+b+1)
    necessary = h**4
    for factor in linear:
        necessary *= factor**8
    F, remainder = divmod(res,necessary)
    assert not remainder and F.total_degree() == 12
    lead = {k:int(c) for k,c in F.to_dict().items() if k[1] == 12}
    assert lead == {(0,12,0,0,0,0):1}
    at2 = univariate(F,2)
    assert [(g.degree(),e) for g,e in at2.factor()[1]] == [(12,1)]
    da, db = F.derivative(0),F.derivative(1)
    for web in G:
        tan = web.compose(a,b,-da,db,ZERO,ZERO)
        assert univariate(tan,2) % at2 != 0
    print("8a: degree-12 factor irreducible over Q; both tangency remainders nonzero")


def points_on_line(A,c):
    points = set()
    for d in A:
        if c != d:
            point = cross(cell(c),cell(d))
            den = gcd(*point)*(-1 if next(x for x in point if x) < 0 else 1)
            points.add(tuple(x//den for x in point))
    return len(points)


def main():
    configs = {record["name"]:tuple(sorted(tuple(x) for x in record["cells"]))
               for record in json.loads((ROOT/"surfaces/invariants/configurations.json").read_text())["configurations"]}
    exact_carlson()
    for name,want in (("7a",[(-2,)]*4+[(0,)]),("8a",[(-2,-2)]*6),("8c",[(-2,)]*4)):
        N = load_forms(name)
        assert check_forms(configs[name],N) == want
        print(name,"exact line conditions and exceptional orders",want)
        if name == "8a":
            resultant_check(N)
            q = {c:points_on_line(configs[name],c) for c in configs[name]}
            assert all(n >= 4 for n in q.values())
            print("8a crossing counts on kept lines",q)


if __name__ == "__main__":
    main()
