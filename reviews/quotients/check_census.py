"""Recompute the bounded Kummer census on the plane normalisation (Sage Python)."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt
from sys import argv

from sage.all import EllipticCurve, FunctionField, PolynomialRing, QuadraticField, ZZ

K = QuadraticField(-1, "i")
i = K.gen()
base = FunctionField(K, "x")
x = base.gen()
Y = PolynomialRing(base, "Y").gen()
quadratic = base.extension(Y**2 - x**3 + x, "y")
y = quadratic.gen()
E = EllipticCurve(quadratic, [-1, 0])
P = E(x, y)
IP = E(-x, i*y)
ring = PolynomialRing(K, "t")
F = ring.fraction_field()
t = F.gen()


@lru_cache(None)
def x_of(z):
    """Use x(zP), so that coprime nonzero z give a birational pair."""
    a, b = map(ZZ, z.list())
    f = base((a*P + b*IP)[0])
    return F(ring(f.numerator().list()) / ring(f.denominator().list()))


twists = (
    lambda f: f,
    lambda f: -1/f,
    lambda f: (f+1)/(f-1),
    lambda f: (1-f)/(1+f),
)


@lru_cache(None)
def parity(f):
    n, d = f.numerator(), f.denominator()
    odd = ring.one()
    for part in (n, d):
        for factor, exponent in part.squarefree_decomposition():
            if exponent % 2:
                odd *= factor
    return odd.monic(), (n.degree() - d.degree()) % 2


def branches(cells):
    p = ring.one()
    infinity = 0
    for cell in cells[1:]:
        factor, at_infinity = parity(cell / cells[0])
        p = p.lcm(factor)
        infinity |= at_infinity
    return p.degree() + infinity


def gaussian_pairs(bound):
    radius = isqrt(bound)
    nums = [K(a+b*i) for a, b in product(range(-radius, radius+1), repeat=2)
            if 0 < a*a + b*b < bound]
    units = (K(1), i, K(-1), -i)
    for a, b in product(nums, repeat=2):
        if a.norm() + b.norm() > bound or not K.ideal(a, b).is_one():
            continue
        if (tuple(a.list()), tuple(b.list())) == min(
            (tuple((u*a).list()), tuple((u*b).list())) for u in units
        ):
            yield a, b


def board(kind, X, Z):
    if kind in "ab":
        return X, Z-X, 1
    return (X+Z)/2, 1, (X-Z)/2


def is_degenerate(kind, X, Z):
    m, S, D = board(kind, X, Z)
    cells = {m+a*S+b*D for a, b in product((-1, 0, 1), repeat=2)}
    return len(cells) < 9 or 0 in cells


seventh = {
    "a": lambda X, Z: 2*X-Z-1,
    "b": lambda X, Z: 2*X-Z,
    "c": lambda X, Z: (X+Z)/2-1,
    "d": lambda X, Z: (X+Z)/2,
}

# These are checked as identities, including at the generic point of each image.
known = {
    "line": lambda X, Z: X+Z,
    "conic plus": lambda X, Z: X*Z-1,
    "conic minus": lambda X, Z: X*Z+1,
    "conic mixed": lambda X, Z: X*Z-X+Z+1,
    "conic i": lambda X, Z: 2*X*Z+i*(Z**2-1),
    "conic -i": lambda X, Z: 2*X*Z-i*(Z**2-1),
    "quartic": lambda X, Z: (X**2+1)**2+4*X*(X**2-1)*Z,
    "quintic": lambda X, Z: X*(Z**2+1)**2-4*Z*(Z**2-1),
}


def constant_obstruction(cells):
    """Return a nonsquare coefficient of a pair product with even divisor."""
    for j, a in enumerate(cells):
        for b in cells[j+1:]:
            f = a*b
            if parity(f)[0] == 1:
                c = f.numerator().leading_coefficient()/f.denominator().leading_coefficient()
                assert c[1] == 0
                if not c[0].is_square():
                    return c[0]
    return None


def main():
    bound = int(argv[1]) if len(argv) > 1 else 10
    pairs = list(gaussian_pairs(bound))
    print(f"{len(pairs)} ordered primitive Gaussian pairs modulo common units", flush=True)
    hist = Counter()
    hits = Counter()
    obstructions = defaultdict(set)
    unknown = {}
    for a, b in pairs:
        ratio = b/a
        for j, k in product(range(4), repeat=2):
            X, Z = twists[j](x_of(a)), twists[k](x_of(b))
            B = [X-1, X, X+1, Z-1, Z, Z+1]
            bB = branches(B)
            for kind, get_cell in seventh.items():
                cell = get_cell(X, Z)
                if cell == 0:
                    hist[kind, "contained"] += 1
                    continue
                cells = B + [cell]
                bA = branches(cells)
                hist[kind, bA] += 1
                if bA > 4:
                    continue
                if is_degenerate(kind, X, Z):
                    hits[kind, "degenerate", bB, bA] += 1
                    continue
                matches = [label for label, relation in known.items() if relation(X, Z) == 0]
                if not matches:
                    key = (kind, a, b, j, k)
                    unknown[key] = (X, Z, bB, bA)
                    continue
                assert len(matches) == 1
                key = (kind, matches[0], bB, bA)
                hits[key] += 1
                if ratio[0] == 0 or ratio[1] == 0:
                    obstructions[key].add(constant_obstruction(cells))
    for kind in seventh:
        print(kind, "histogram", {n: v for (k, n), v in sorted(hist.items(), key=str) if k == kind})
    for key, count in sorted(hits.items()):
        print(key, count, sorted(map(str, obstructions.get(key, set()))))
    for key, data in unknown.items():
        print("NEW", key, data)
    print("counts", sum(hits.values()), len(unknown))


if __name__ == "__main__":
    main()
