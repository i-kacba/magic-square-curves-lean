"""Audit the algebraic sign characters, with direct finite-field counts."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from json import loads
from math import gcd, prod
from pathlib import Path

import sympy as sp

ROOT = Path(".")
GRID = list(product((-1, 0, 1), repeat=2))
FORMS = [(1,i,j) for i,j in GRID]
PRIMES = (5,7,11,13,17,19,23)
VARS = m,S,D = sp.symbols("m S D")
t,x = sp.symbols("t x")
RHO_K3 = dict(zip(("I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI"),
                  (19,20,20,20,20,20,19,18,18,19,19,19,20,19,18,19)))


def read(path):
    return loads((ROOT/path).read_text())


def dot(a,b):
    return sum(u*v for u,v in zip(a,b))


def cross(a,b):
    return tuple(a[j]*b[k]-a[k]*b[j] for j,k in ((1,2),(2,0),(0,1)))


def point(p):
    scale = gcd(*p)
    if next(u for u in p if u) < 0:
        scale = -scale
    return tuple(u//scale for u in p)


CROSS = {}
for a,b in combinations(range(9),2):
    p = point(cross(FORMS[a],FORMS[b]))
    CROSS.setdefault(p,set()).update((a,b))
TRIPLES = {p:frozenset(indices) for p,indices in CROSS.items() if len(indices)==3}


def sc(number):
    f = sp.Rational(number)
    num = int(f.p*f.q)
    assert num
    return (-1 if num<0 else 1)*prod(p for p,r in sp.factorint(abs(num)).items() if r%2)


def chi(a,p):
    return 0 if a%p==0 else (1 if pow(int(a)%p,(p-1)//2,p)==1 else -1)


@lru_cache(None)
def tables(p,k):
    dummy = next(a for a in range(2,p) if chi(a,p)==-1)
    elems = list(product(range(p),range(p) if k==2 else (0,)))
    roots = {}
    for a,b in elems:
        roots[((a*a+dummy*b*b)%p,2*a*b%p)] = (a,b)
    character = {v:0 if v==(0,0) else (1 if v in roots else -1) for v in elems}
    return elems, roots, character


def charsum(cells,p,k=1):
    """Use charts (m:S:1), (m:1:0) and (1:0:0)."""
    elems,_,ch = tables(p,k)
    def row(s,d):
        shifts = [(i*s[0]+j*d[0],i*s[1]+j*d[1]) for i,j in (GRID[a] for a in cells)]
        return sum(prod(ch[((u+a)%p,(v+b)%p)] for a,b in shifts) for u,v in elems)
    return 1+row((1,0),(0,0))+sum(row(s,(1,0)) for s in elems)


def key(cells):
    return min(tuple(sorted(GRID.index((a*j,b*i) if swap else (a*i,b*j))
                            for i,j in (GRID[c] for c in cells)))
               for a,b,swap in product((-1,1),(-1,1),(False,True)))


def quartic_char(T):
    a,b,c,d = T
    signs = []
    for (a0,b0),(c0,d0) in [((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]:
        P,Q = cross(FORMS[a0],FORMS[b0]),cross(FORMS[c0],FORMS[d0])
        value = prod(dot(FORMS[u],tuple(x+y for x,y in zip(P,Q))) for u in T)
        signs.append(sc(value))
    assert signs[0] == signs[1] == signs[2]
    return signs[0]


def explicit_split(equation,cells):
    f = sp.Poly(sp.sympify(equation.replace("^","**"), locals={"m":m,"S":S,"D":D}), *VARS)
    def at(P):
        return f.as_expr().subs(dict(zip(VARS,P)), simultaneous=True)
    candidate = [p for p in CROSS if at(p)==0]
    P = candidate[-1]
    if f.total_degree()==1:
        Q = candidate[0]
        assert Q != P
        phi = [a+t*b for a,b in zip(P,Q)]
        d = 1
    else:
        assert f.total_degree()==2
        e = [(1,0,0),(0,1,0),(0,0,1)]
        A,B = next((a,b) for a,b in combinations(e,2) if dot(P,cross(a,b)))
        V = [a+t*b for a,b in zip(A,B)]
        v = at(V)
        pol = at([a+b for a,b in zip(P,V)])-v
        phi = [sp.expand(v*a-pol*b) for a,b in zip(P,V)]
        d = 2
    assert sp.expand(at(phi))==0
    ps = [sp.Poly(dot(FORMS[a],phi),t) for a in cells]
    assert all(ps)
    f = sp.prod(ps)
    assert (len(cells)*d-f.degree())%2==0
    assert all(r%2==0 for _,r in f.factor_list()[1])
    return sc(f.LC())


def node_character(T,p0,p,remaining):
    """Obtain the permutation from squaring in F_(p^2), then test its eigenline."""
    _,roots,_ = tables(p,2)
    a = remaining[0]
    denominator = dot(FORMS[a],p0)
    signs = {}
    for c in remaining[1:]:
        ratio = (dot(FORMS[c],p0)*pow(denominator,-1,p))%p
        u,v = roots[ratio,0]
        assert (u==0) != (v==0)
        signs[c] = 1 if v==0 else -1
    value = chi(prod(dot(FORMS[c],p0) for c in T),p)
    nodes = list(product((-1,1),repeat=len(remaining)-1))
    for node in nodes:
        before = prod(s for c,s in zip(remaining[1:],node) if c in T)
        after = prod(s*signs[c] for c,s in zip(remaining[1:],node) if c in T)
        assert after == value*before


def fsplitting():
    units = {a for a in range(24) if gcd(a,24)==1}
    missing = []
    for n in range(1,len(units)+1):
        for X in combinations(sorted(units),n):
            if 1 not in X or any(a*b%24 not in X for a,b in product(X,repeat=2)):
                continue
            if set(X).isdisjoint((5,7,11,13)):
                fixed = tuple(c for c in (-6,-3,-2,-1,1,2,3,6)
                              if all(chi(c,p)==1 for p in X if p!=1))
                missing.append((X,fixed))
    assert {row[0] for row in missing} == {(1,),(1,17),(1,19),(1,23)}
    print("Subgroups without a census prime, with fixed square classes:",missing)


def main():
    report = read("exotic/second/data/ns_field.json")
    config = read("surfaces/invariants/configurations.json")["configurations"]
    lats = read("surfaces/picard/split_lattice.json")
    curves = read("surfaces/picard/split_curves.json")
    chars = read("surfaces/picard/charpolys.json")
    traces = read("surfaces/picard/frobenius_traces.json")

    determinants = {dot(a, cross(b,c)) for a,b,c in product(FORMS, repeat=3)}
    assert determinants == set(range(-4,5))
    dp = {}
    for T in combinations(range(9),4):
        if any(set(U)<=set(T) for U in TRIPLES.values()):
            continue
        a = quartic_char(T)
        assert a==report["dP_characters"][",".join(map(str,T))]
        for p in PRIMES:
            assert charsum(T,p)==p*chi(a,p)
        dp[T] = a
    print("Four-line determinant/point-count checks:",Counter(dp.values()))

    k3 = {}
    for lab,rec in lats.items():
        T = curves[lab]["cells"]
        basis = [explicit_split(rec["curves"][i],T) for i in rec.get("basis",[])]
        n3 = sum(U<=set(T) for U in TRIPLES.values())
        assert len(basis)==RHO_K3[lab]-16-n3
        assert basis==[sc(rec["sqrt_fields"][i]) for i in rec.get("basis",[])]
        for p in PRIMES:
            assert charsum(T,p)==traces[f"{p}^1"][lab]
            if p in (5,7):
                assert charsum(T,p,2)==traces[f"{p}^2"][lab]
            row = chars[lab]["primes"].get(str(p),[])
            if len(row)==1:
                P = sp.Poly(sp.sympify(row[0]["charpoly"].replace("^","**")),x)
                for c in basis:
                    P,remainder = divmod(P,sp.Poly(x-chi(c,p)*p,x))
                    assert remainder.is_zero
        k3[key(T)] = lab,basis
    print("Six-line certified split basis characters:",k3)

    for record in config:
        if record["k"]!=7:
            continue
        A = {GRID.index(tuple(c)) for c in record["cells"]}
        trip = {p:U for p,U in TRIPLES.items() if U<=A}
        pieces = Counter()
        for p,U in trip.items():
            B = sorted(A-U)
            for n in (2,4):
                for T in combinations(B,n):
                    c = sc(prod(dot(FORMS[len_id],p) for len_id in T))
                    for prime in PRIMES:
                        node_character(T,p,prime,B)
                    pieces["node",T,c] += 1
        for T in combinations(sorted(A),4):
            if T in dp:
                pieces["dP",T,dp[T]] += 1
        for T in combinations(sorted(A),6):
            lab,cs = k3[key(T)]
            for c in cs:
                pieces["K3:"+lab,T,c] += 1
        actual = report["configurations"][record["name"]]
        assert pieces==Counter((kind,tuple(T),c) for kind,T,c in actual["pieces"])
        counts = Counter({1:1+len(trip)})
        for (_,_,c),mult in pieces.items():
            counts[c] += mult
        assert sum(counts.values())==actual["rho"] and counts[1]==actual["rho_over_Q"]
        classes = {1}
        for c in counts:
            classes |= {sc(d*c) for d in classes}
        assert classes == set(actual["square_class_group"])
        print(record["name"],"character multiplicities",dict(sorted(counts.items())))
        if record["name"] in ("7a","7b","7f"):
            print("  normalized NS traces:",
                  {p:sum(n*chi(c,p) for c,n in counts.items()) for p in PRIMES})
    fsplitting()


if __name__ == "__main__":
    main()
