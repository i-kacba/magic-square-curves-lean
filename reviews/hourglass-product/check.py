"""Exact independent checks for the hourglass referee report."""

from collections import Counter
from itertools import combinations
from math import gcd, prod

import sympy as sp


def zero(expr):
    assert sp.expand(expr) == 0, sp.factor(expr)


def product_identities():
    a, b, p, q, z, t = sp.symbols("a b p q z t")
    F = a**2*b - 2*a*b**2 + 1
    J = -a**2*b**2 - a + 2*b
    psi = b*p*(z**2-b) - z*q*(z**2-a)
    cell = F*z**2 + 2*p*q*z + J
    zero(b*(a-z**2)*(b-z**2)*cell + psi**2
         - b**2*(z**2-b)**2*(p**2-a**3+1)
         - z**2*(z**2-a)**2*(q**2-b**4+b)
         - b**2*(a-b)**2*(z**6-1))

    def red(value):
        return sp.rem(sp.expand(value), z**2-z+1, z)

    S, D = z**2*F-z*J, -z*F+z**2*J
    corners = ((1,1), (0,1), (-1,0), (-1,-1), (0,-1), (1,0))
    for k, ((i,j), factor) in enumerate(zip(corners, (-1,z**2,z,1,-z**2,-z))):
        assert red(t+i*S+j*D-factor*(F*z**(2*k)-t*z**k+J)) == 0
    matrix = sp.Matrix([[0,1,0], [z**2,0,-z], [-z,0,z**2]])
    assert red(matrix.det()-(2*z-1)) == 0
    assert red(4*(S**2+S*D+D**2)-3*t**2+3*(t**2-4*F*J)) == 0

    delta = 4*((a**3-1)*b*(b**3-1)-F*J)
    w = z**2
    assert red(delta-4*(a-b)*prod(a*b+r*b+r**2 for r in (1,w,w**2))) == 0
    zero(F+J+(a*b-1)*(a*b-a+2*b+1))
    for r in (1,w,w**2):
        assert red(sp.together((J+r**2*F).subs(b,r/a)).as_numer_denom()[0]) == 0
        assert red(F.subs({a:r*a,b:r*b})-F) == 0
        assert red(J.subs({a:r*a,b:r*b})-r*J) == 0
        dF, dJ = [tuple(red(sp.diff(f,v).subs({a:r,b:r})) for v in (a,b))
                    for f in (F,J)]
        assert dF == (0, red(-3*r**2)) and dJ == (-3, 0)
    roots = (1,w,w**2)
    for r,s in combinations(roots,2):
        other = next(value for value in roots if value not in (r,s))
        for aa,bb in ((r,s),(s,r)):
            assert red(F.subs({a:aa,b:bb})) != 0
            assert red((J+other*F).subs({a:aa,b:bb})) == 0

    for fixed, free in ((a,b), (b,a)):
        assert sp.gcd(F.subs(fixed,1), J.subs(fixed,1), free).as_poly(free).monic().as_expr() == free-1
    squared_ratio = 4*(a**3-1)*b*(b**3-1)/F**2
    assert sp.cancel(squared_ratio.subs(b,1/a)
                     + 4*((a**2+a+1)/(a*(a+2)))**2) == 0
    assert sp.cancel(squared_ratio.subs(b,(a-1)/(a+2))
                     + 36*((a-1)/(a**2-2*a+4))**2) == 0
    zero(F.subs(b,0)-1)
    zero(sp.expand(F).coeff(a,2)-b)
    zero(sp.expand(J).coeff(a,2)+b**2)
    zero(sp.expand(F).coeff(b,2)+2*a)
    zero(sp.expand(J).coeff(b,2)+a**2)
    assert sp.expand(J).coeff(a,2).coeff(b,2) == -1
    print("Product identities, base points and discriminant passed.")


def intersection_counts(lines):
    points = {}
    for (i,u),(j,v) in combinations(enumerate(lines),2):
        cross = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
        factor = gcd(*cross)
        if next(n for n in cross if n) < 0:
            factor = -factor
        key = tuple(n//factor for n in cross)
        points.setdefault(key,set()).update((i,j))
    return Counter(map(len,points.values()))


def arrangement_and_conic():
    grid = [(i,j) for i in (-1,0,1) for j in (-1,0,1)]
    assert intersection_counts([(1,i,j) for i,j in grid]) == {2:12,3:8}
    assert intersection_counts([(1,0,0),(0,1,0),(0,0,1),
        (1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)]) == {2:6,3:4,4:3}
    triples = [set(triple) for triple in combinations(grid,3)
               if sp.Matrix([(1,*p) for p in triple]).det() == 0]
    assert len(triples) == 8
    six_sets = {frozenset(six) for six in combinations(grid,6)
                if not any(t <= set(six) for t in triples)}
    for sign in (1,-1):
        six = frozenset((i,j) for i,j in grid if i*i-sign*i*j+j*j == 1)
        six_sets.remove(six)
        for missing in set(grid)-six:
            assert sum(t-six == {missing} for t in triples) == (3 if missing == (0,0) else 2)
    assert not six_sets
    m,s,d = sp.symbols("m s d")
    conic = 3*m*m-4*(s*s+s*d+d*d)
    for offset, expr in ((s,s+2*d),(d,2*s+d),(s+d,s-d)):
        zero(3*(m*m-offset**2)-expr**2-conic)
    n = sp.symbols("n")
    c2 = 13*n**2-38*n+36
    k2 = (6*n-9)**2-8*(n-2)**2
    zero(3*c2-k2-(11*n**2-38*n+59))
    assert sp.discriminant(3*c2-k2,n) == -1152
    print("Arrangements, six-set census and arithmetic identities passed.")


def kummer_and_counts():
    s,z,w = sp.symbols("s z w")
    f = s*(s-1)*(s+1)*(s-2)*(2*s-1)
    inverse = (w*z-(1-w))/(z-1)
    sextic = sp.cancel((z-1)**6*f.subs(s,inverse))
    assert sp.rem(sextic-3*(2*w-1)*(z**6-1), w**2-w+1, w) == 0
    assert sp.Rational(3*3*3*4,2*2) == 27
    cells = ((-1,-1),(-1,0),(0,-1),(0,0),(0,1),(1,0),(1,1))
    expected = {5:(10,2), 11:(22,14), 13:(30,4), 23:(46,14), 37:(174,36), 47:(94,-34)}
    for p in map(int, sp.primerange(5,110)):
        points = [(1,s,d) for s in range(p) for d in range(p)]
        points += [(0,1,d) for d in range(p)] + [(0,0,1)]
        squares = {i*i%p for i in range(1,p)}

        def char(n):
            return 0 if n == 0 else (1 if n in squares else -1)

        traces = [sum(char(prod(m+i*s+j*d for i,j in cells if (i,j) != omit)%p)
                      for m,s,d in points) for omit in cells]
        assert len(set(traces[:3]+traces[4:])) == 1
        if p%3 == 2:
            assert traces[3] == 2*p
        if p in expected:
            assert (traces[3],traces[0]) == expected[p]
    print("Kummer constants and selected finite-field counts passed.")


if __name__ == "__main__":
    product_identities()
    arrangement_and_conic()
    kummer_and_counts()
