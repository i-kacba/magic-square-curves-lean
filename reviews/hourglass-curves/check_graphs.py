"""Exact checks for the hourglass grid and its degree-one projections."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

from sage.all import CyclotomicField, PolynomialRing, matrix

# Labels are *, 1, omega, omega^2 on each side, with * = infinity or 0.
left = ((1, 0, 0), (1, 1, 1), (3, 1, 0), (3, 0, 1))
moduli = (4, 2, 2)


def add(x, y):
    return tuple((a + b) % n for a, b, n in zip(x, y, moduli))


def scale(k, x):
    return tuple(k*a % n for a, n in zip(x, moduli))


def order(x):
    return next(k for k in (1, 2, 4) if not any(scale(k, x)))


right = tuple(scale(-1, v) for v in left)


def generated(vectors):
    v = {(0, 0, 0)}
    for x in vectors:
        v = {add(y, scale(k, x)) for y in v for k in range(order(x))}
    return len(v)


def cost(x):
    return 4 - 4 // order(x)


def check_setup():
    assert generated(left) == generated(right) == 16
    signatures = Counter()
    for g, h in product(left, right):
        kernel = [(i, j) for i, j in product(range(4), repeat=2)
                  if not any(add(scale(i, g), scale(j, h)))]
        assert kernel in ([(0, 0), (2, 2)], [(0, 0), (1, 1), (2, 2), (3, 3)])
        signatures[len(kernel)] += len(kernel)
    assert signatures == {2: 24, 4: 16}
    characters = list(product(*(range(n) for n in moduli)))

    def dimension(character, inertia):
        if not any(character):
            return 0
        ratios = [sum(Fraction(c*x, n) for c, x, n in zip(character, g, moduli))
                  for g in inertia]
        return -1 + sum((-r) % 1 for r in ratios)

    dimensions = [[dimension(c, g) for c in characters] for g in (left, right)]
    assert [sum(row) for row in dimensions] == [9, 9]
    assert sum(x*y for x, y in zip(*dimensions)) == 7
    print("Inertia: 24 A1, 16 quarter points, factor genera 9, pg 7")


def partitions(n, minimum=1):
    if n == 0:
        yield ()
    for k in range(minimum, n + 1):
        for tail in partitions(n-k, k):
            yield (k,) + tail


def profiles(d, source, target):
    # Fill the four marked target fibres separately, allocating each marked
    # source point at most once. Unallocated sources lie off the target grid.
    fillings = []
    for h in target:
        rows = set()
        for part in partitions(d):
            for size in range(len(part) + 1):
                for labels in combinations(range(4), size):
                    for slots in permutations(range(len(part)), size):
                        placed = tuple(zip(labels, (part[i] for i in slots)))
                        tail = tuple(e for i, e in enumerate(part) if i not in slots)
                        wt = sum(cost(add(source[i], scale(e, h))) for i, e in placed)
                        wt += sum(cost(scale(e, h)) for e in tail)
                        if wt <= 8:
                            rows.add((placed, tail, wt))
        fillings.append(rows)

    def search(j, seen, weight, parts):
        if j == 4:
            if weight + 3*(4-len(seen)) <= 8 and sum(
                len(placed) + len(tail) for placed, tail in parts
            ) >= 2*d + 2:
                yield parts
            return
        for placed, tail, wt in fillings[j]:
            labels = {i for i, _ in placed}
            if not labels & seen and weight + wt <= 8:
                yield from search(j+1, seen | labels, weight+wt, parts+((placed, tail),))

    return list(search(0, set(), 0, ()))


def check_profiles():
    for source, target in ((left, right), (right, left)):
        d2, d3, d4 = (profiles(d, source, target) for d in (2, 3, 4))
        assert len(d2) == 12 and len(d3) == 1 and not d4
        for profile in d2:
            assert Counter((tuple(e for _, e in placed), tail) for placed, tail in profile) == {
                ((1, 1), ()): 2, ((), (2,)): 2,
            }
        assert d3[0] == tuple((((i, 1),), (2,)) for i in range(4))
        print("Profiles of degrees 2, 3, 4:", len(d2), len(d3), len(d4))


def p1(v):
    return (v[0]/v[1], K.one()) if v[1] else (K.one(), K.zero())


def mobius(pairs):
    rows = [[x*v, y*v, -x*u, -y*u] for (x, y), (u, v) in pairs]
    a, b, c, d = matrix(K, rows).right_kernel().basis()[0]
    assert a*d != b*c
    scalar = next(x for x in (a, b, c, d) if x)
    return tuple(x/scalar for x in (a, b, c, d))


def check_mobius():
    branch1 = [(K.one(), K.zero())] + [(q, K.one()) for q in (1, w, w*w)]
    branch2 = [(q, K.one()) for q in (0, 1, w, w*w)]
    maps = {mobius(zip(triple, images))
            for triple in combinations(branch1, 3) for images in permutations(branch2, 3)}
    assert len(maps) == 60
    counts = Counter()
    Px = PolynomialRing(K, 'x')
    x = Px.fraction_field().gen()
    for a, b, c, d in maps:
        images = [p1((a*s+b*t, c*s+d*t)) for s, t in branch1]
        labels = [branch2.index(q) if q in branch2 else None for q in images]
        inertia = [add(g, right[j]) if j is not None else g for g, j in zip(left, labels)]
        inertia += [h for j, h in enumerate(right) if j not in labels]
        wt = sum(cost(g) for g in inertia)
        if wt > 8:
            continue
        size = generated(inertia)
        genus = 1 + Fraction(size, 2)*(Fraction(wt, 4) - 2)
        y = (a*x+b)/(c*x+d)
        F = x*x*y - 2*x*y*y + 1
        J = -(x*x*y*y + x - 2*y)
        S = z*z*F - z*J
        D = -z*F + z*z*J
        m2 = 4*(x**3-1)*y*(y**3-1)
        assert F and any(r.derivative() for r in (J/F, m2/F**2))
        if genus == 0:
            if 4*(S*S+S*D+D*D) == 3*m2:
                label = "MR conic"
            else:
                zeros = [s for s, value in (("S", S), ("D", D), ("S+D", S+D)) if not value]
                assert len(zeros) == 1
                label = zeros[0]
            counts[genus, label, size] += 1
            continue
        assert genus == 1
        factors = [(2*m2-2*S*D, S-D), (2*m2+2*S*(S+D), 2*S+D),
                   (2*m2+2*D*(S+D), S+2*D)]
        hits = [j for j, (q, ell) in enumerate(factors) if q*q == 3*m2*ell*ell]
        assert len(hits) == 1
        j = hits[0]
        q, ell = factors[j]
        m = q / (sqrt3*ell)
        assert m*m == m2
        projection = S/D
        assert max(projection.numerator().degree(), projection.denominator().degree()) == 4
        print("Elliptic graph", labels, "degree", size, "quartic", "ABC"[j])
        counts[genus, "ABC"[j], size] += 1
    assert counts == {
        (0, "MR conic", 4): 4, (0, "S", 2): 2, (0, "D", 2): 2, (0, "S+D", 2): 2,
        (1, "A", 4): 2, (1, "B", 4): 2, (1, "C", 4): 2,
    }
    print(counts)


def check_cubics():
    # Inversion on both lines conjugates the reverse orientation to this one.
    Qw = CyclotomicField(3)
    omega = Qw.gen()
    R = PolynomialRing(Qw, ("r", "L"))
    r, L = R.gens()
    P = PolynomialRing(R, "x")
    x = P.gen()
    numerator = (x-r)**2
    denominator = L*(x**3-1) + r*r*x*x + x - 2*r
    discr = []
    for c in (1, omega, omega*omega):
        q, remainder = (numerator - c*denominator).quo_rem(x-c)
        assert not remainder
        discr.append(q[1]**2 - 4*q[2]*q[0])
    U = PolynomialRing(Qw, "r")
    t = U.gen()
    to_u = R.hom([t, 0], U)
    res = [to_u(discr[0].resultant(h, L)) for h in discr[1:]]
    assert all(f.degree() == 8 for f in res)
    assert res[0].gcd(res[1]) == 1
    print("Degree 3: both exact resultants have degree 8 and gcd 1")


def check_conic():
    P = PolynomialRing(K, "t")
    t = P.gen()
    m = 2*t+sqrt3
    S = 2+sqrt3*t
    D = t*m
    assert 2*m*m-2*S*D == sqrt3*m*(S-D)
    for s in (-1, 1):
        assert m+s*D == m*(1+s*t)
        assert m+s*S == (2+s*sqrt3)*(t+s)
        assert m+s*(S+D) == 2*s*(t+(sqrt3+s)/2)**2
        assert (2+s*sqrt3)/2 == ((1+s*sqrt3)/2)**2
    print("Conic A: four odd places and all leading constants relative to m are squares in Q(zeta_12)")


K = CyclotomicField(12)
z = K.gen()**2
w = z*z
sqrt3 = K.gen() + 1/K.gen()
assert sqrt3**2 == 3
check_setup()
check_profiles()
check_mobius()
check_cubics()
check_conic()
