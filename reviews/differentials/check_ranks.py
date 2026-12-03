"""Exact independent coefficient matrices for cell and exceptional divisors."""

import argparse
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
from time import monotonic

from flint import nmod_mat, nmod_mpoly_ctx

ROOT = Path(__file__).resolve().parents[2]
PRIME = 65521
GRID = tuple(product(range(-1, 2), repeat=2))
CTX = nmod_mpoly_ctx.get(("f", "s", "u", "v"), PRIME)
f, s, u, v = CTX.gens()


def cross(a, b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i,j in ((1,2),(2,0),(0,1)))


def powers_of(total):
    return [(total-i-j, j, i) for i in range(total+1) for j in range(total-i+1)]


def basis(a, m):
    return [(alpha,beta) for alpha in powers_of(a) for beta in powers_of(m)
            if alpha[2]*beta[2] == 0]


def collinear(cells):
    return tuple((a,b,c) for a,b,c in combinations(cells,3)
                 if tuple(2*z for z in b) == tuple(x+y for x,y in zip(a,c)))


def cell(c):
    return (1,*c)


def tensor_chart(rows, forms):
    """Use adjugate columns to pull back x and x cross dx, with determinant units omitted."""
    C = [cross(rows[i], rows[j]) for i,j in ((1,2),(2,0),(0,1))]
    det = sum(a*b for a,b in zip(C[0],rows[0]))
    assert det % PRIME
    x = [sum(C[i][j]*forms[i] for i in range(3)) for j in range(3)]
    dx = [X.derivative(0)*u+X.derivative(1)*v for X in x]
    return x,cross(x,dx)


def chart_products(variables, degree):
    powers = [[X**e for e in range(degree+1)] for X in variables]
    return {alpha:powers[0][alpha[0]]*powers[1][alpha[1]]*powers[2][alpha[2]]
            for alpha in powers_of(degree)}


@lru_cache(maxsize=30)
def line_rows(c, a, m):
    axes = ((0,0,1),(0,1,0),(1,0,0))
    for L,S in product(axes, repeat=2):
        if sum(x*y for x,y in zip(L,cross(cell(c),S))):
            break
    x,w = tensor_chart((L,cell(c),S),(CTX.constant(1),f,s))
    xp, wp = chart_products(x,a), chart_products(w,m)
    B = basis(a,m)
    tables = {}
    for k,(alpha,beta) in enumerate(B):
        for (i,j,h,_), coefficient in (xp[alpha]*wp[beta]).to_dict().items():
            if i <= m//2:
                tables.setdefault((i,j,h),[0]*len(B))[k] = int(coefficient)
    return tables


@lru_cache(maxsize=24)
def node_rows(triple, c0, a, m):
    P,_,Q = triple
    # Use the direction ℓ_Q/ℓ_P itself, an étale coordinate at a generic point.
    x,w = tensor_chart((cell(c0),cell(P),cell(Q)),(CTX.constant(1),f*f,f*f*s))
    xp, wp = chart_products(x,a), chart_products(w,m)
    B = basis(a,m)
    tables = {}
    for k,(alpha,beta) in enumerate(B):
        for (i,j,h,_), coefficient in (xp[alpha]*wp[beta]).to_dict().items():
            if i < 6*((m+1)//2):
                tables.setdefault((i,j,h),[0]*len(B))[k] = int(coefficient)
    return tables


def even_orbits(cells):
    def maps(pt):
        for swap in (False,True):
            x,y = pt[::-1] if swap else pt
            yield from ((x*a,y*b) for a,b in product((-1,1), repeat=2))

    transforms = [dict(zip(GRID,images)) for images in zip(*(maps(c) for c in GRID))
                  if {images[GRID.index(c)] for c in cells} == set(cells)]
    unseen = {frozenset(T) for k in range(0,len(cells)+1,2)
              for T in combinations(cells,k)}
    while unseen:
        T = min(unseen,key=lambda C:(len(C),tuple(sorted(C))))
        orb = {frozenset(g[c] for c in T) for g in transforms}
        unseen -= orb
        yield T,len(orb)


def matrix(rows, n):
    return nmod_mat(len(rows),n,[entry for row in rows for entry in row], PRIME)


def calculate(cells, m, T):
    M = {c:(m+int(c in T))//2 for c in cells}
    a = sum(M.values())-2*m-len(T)//2
    if a < 0:
        return 0,0
    n = len(basis(a,m))
    rows = [row for c in M for (i,_,h),row in line_rows(c,a,m).items()
            if 2*i+h+int(c in T) < 2*M[c]]
    L = matrix(rows,n)
    K, dl = L.nullspace()
    if dl == 0:
        return 0,0
    K = nmod_mat(n,dl,[int(K[i,j]) for i in range(n) for j in range(dl)],PRIME)
    regular = []
    for triple in collinear(cells):
        c0 = next(c for c in cells if c not in triple)
        need = 2*sum(M[c] for c in triple)-sum(c in T for c in triple)
        rows = [row for (i,_,_),row in node_rows(triple,c0,a,m).items() if i < need]
        regular.extend(list((matrix(rows,n)*K).tolist()))
    return dl,dl-matrix(regular,dl).rank()


def expected(name,m):
    if name == "9a":
        return {2:(0,0),3:(1,0),4:(16,1),5:(12,0),6:(226,0)}.get(m)
    if m == 4:
        return {"7a":(1,0),"8a":(2,0),"8c":(1,0)}.get(name,(0,0))
    if m == 8:
        return {"7a":(1,0),"8a":(3,0),"8c":(1,0)}.get(name,(0,0))
    return (0,0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("configs",help="space-separated configuration names")
    parser.add_argument("degrees",help="space-separated degrees")
    args = parser.parse_args()
    data = json.loads((ROOT/"surfaces/invariants/configurations.json").read_text())
    configs = {record["name"]:tuple(sorted(tuple(x) for x in record["cells"]))
               for record in data["configurations"]}
    configs["9a"] = GRID
    for m in map(int,args.degrees.split()):
        line_rows.cache_clear()
        node_rows.cache_clear()
        for name in args.configs.split():
            t = monotonic()
            cells = configs[name]
            sums = [0,0]
            orbits = list(even_orbits(cells))
            assert sum(n for _,n in orbits) == 1 << (len(cells)-1)
            for T,n in orbits:
                values = calculate(cells,m,T)
                if name != "9a" and any(values):
                    assert not T
                sums = [d+n*e for d,e in zip(sums,values)]
            print(name,m,len(orbits),tuple(sums),f"{monotonic()-t:.2f}s",flush=True)
            assert tuple(sums) == expected(name,m)


if __name__ == "__main__":
    main()
