"""Audit all real slopes needed in the bounded Kummer finiteness corollary."""

from itertools import product
from math import gcd

from flint import fmpz_poly

x = fmpz_poly([0,1])
one = fmpz_poly([1])
f = x**3-x


def double(n,d):
    return (n*n+d*d)**2,4*n*d*(n*n-d*d)


def multiples():
    psi3 = 3*x**4-6*x*x-1
    psi4_div_4y = x**6-5*x**4-5*x*x+1
    return {1:(x,one), 2:double(x,one),
            3:(x*psi3**2-8*f*psi4_div_4y,psi3**2),
            4:double(*double(x,one))}


def shifted(n,d):
    yield n,d
    yield -d,n
    yield n+d,n-d
    yield d-n,d+n


def odd(poly):
    return multiply(fac for fac,e in poly.factor_squarefree()[1] if e%2)


def multiply(factors):
    out = one
    for f in factors:
        out *= f
    return out


def branch_number(cells):
    # All cells already use the same homogeneous trivialization, so its
    # denominator cancels in every ratio. Relative parity is a symmetric difference.
    masks = [odd(c) for c in cells]
    reference = masks[0]
    union = one
    for mask in masks[1:]:
        h = mask.gcd(reference)
        ratio = (mask * reference) // (h*h)
        union = (union*ratio) // union.gcd(ratio)
    return union.degree()+int(len({c.degree()%2 for c in cells}) > 1)


def main():
    funcs = multiples()
    hits = []
    checked = 0
    for a,b in product(funcs,repeat=2):
        norm = a*a+b*b
        if gcd(a,b) != 1 or norm > 18:
            continue
        shifts = list(product(shifted(*funcs[a]),shifted(*funcs[b]))) if norm <= 14 else [
            (funcs[a],funcs[b])]
        for twist,((u,v),(s,t)) in enumerate(shifts):
            X,Xp,H = u*t,s*v,v*t
            for name in ("7b","7d","7g","7a"):
                if name == "7b":
                    m,S,D = X,Xp-X,H
                    kept = [(i,j) for i in (0,1) for j in (-1,0,1)] + [(-1,-1)]
                elif name == "7d":
                    m,S,D = X,X-Xp,H
                    kept = [(i,j) for i in (-1,0) for j in (-1,0,1)] + [(1,0)]
                else:
                    m,S,D = X+Xp,2*H,X-Xp
                    kept = [(i,j) for i in (-1,0,1) for j in (-1,1)]
                    kept += [(-1 if name == "7g" else 0,0)]
                all_cells = { (i,j):m+i*S+j*D for i in (-1,0,1) for j in (-1,0,1) }
                checked += 1
                if not all(all_cells.values()) or len({tuple(c.coeffs()) for c in all_cells.values()}) != 9:
                    continue
                branch = branch_number([all_cells[c] for c in kept])
                if branch <= 4:
                    assert name == "7a" and branch == 4 and X*Xp == -H*H
                    hits.append((name,a,b,twist))
    assert len(hits) == 4
    print(checked, "configuration cases;", hits)


if __name__ == "__main__":
    main()
