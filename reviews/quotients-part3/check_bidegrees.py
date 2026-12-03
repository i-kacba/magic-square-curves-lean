"""Verify the bounded degree-two graph census using squarefree gcds."""
from itertools import product
from math import gcd
import sys

from flint import fmpz_poly, nmod_poly


def numerators(pn, pd, qn, qd):
    a, b, c, d = pn**2, pd**2, qn**2, qd**2
    return a*c + (b-a)*d, 2*(a-b)*(c-d) + b*d


def odd(f):
    """Finite roots of odd multiplicity, for degree < characteristic."""
    residual = f.gcd(f.derivative())
    layer = f // residual
    result = f**0
    exponent = 1
    while layer.degree() > 0:
        shared = layer.gcd(residual)
        if exponent % 2:
            result *= layer // shared
        residual, layer = residual // shared, shared
        exponent += 1
    return result


def count_lower_bound(f, g):
    if not f or not g:
        return 0
    infinity = int(f.degree() % 2 or g.degree() % 2)
    if max(h.degree() - 2*h.gcd(h.derivative()).degree() for h in (f, g)) >= 5:
        return 5
    a, b = odd(f), odd(g)
    return a.degree() + b.degree() - a.gcd(b).degree() + infinity


def main(mode, bound, part, parts):
    assert mode in ('a', 'b')
    p = 10007
    rows = list(product(range(-bound, bound+1), repeat=3))
    data = [(j, c, gcd(*c), next((v for v in c if v), 0), nmod_poly(list(reversed(c)), p))
            for j, c in enumerate(rows)]
    t = nmod_poly([0, 1], p)
    fixed_a = t*t - 2*t - 1, t*t + 1
    fixed_b = t*t - 2*t + 2, t*t - 2
    total = 0
    for i, nc, g, sign, n in data:
        if sign <= 0:
            continue
        for j, dc, h, _, d in data:
            if (i*len(rows)+j) % parts != part:
                continue
            if not d or max(n.degree(), d.degree()) != 2 or gcd(g, h) != 1:
                continue
            if n.gcd(d).degree() and fmpz_poly(list(reversed(nc))).gcd(fmpz_poly(list(reversed(dc)))).degree():
                continue
            u, v, s = n*n, n*d, d*d
            if mode == 'a':  # a is the free parameter and b=n/d
                f, g2 = numerators(*fixed_a, u-2*v+2*s, u-2*s)
            else:
                f, g2 = numerators(u-2*v-s, u+s, *fixed_b)
            lower = count_lower_bound(f, g2)
            assert lower >= 5, (mode, nc, dc, lower)
            total += 1
    print(mode, bound, part, parts, total, flush=True)


if __name__ == '__main__':
    mode, bound, part, parts = sys.argv[1:]
    main(mode, int(bound), int(part), int(parts))
