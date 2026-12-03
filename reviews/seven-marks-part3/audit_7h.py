"""Independent exact translate census for the single intersecting pair on 7h."""

from itertools import product

from sage.all import EllipticCurve, FunctionField, PolynomialRing, QQbar
from sage.rings.qqbar import number_field_elements_from_algebraics


E = EllipticCurve(QQbar, [-1, 0])
I = QQbar(-1).sqrt()
TORSION_X = (0, 1, -1)


def gaussian(curve, P, a, b, i):
    return P if P.is_zero() else a*P + b*curve(-P[0], i*P[1])


def points(x):
    return [E(x, y) for y in set((x**3-x).sqrt(all=True))]


def offsets(form, a, b):
    """Graph offsets from nodes, infinity and tangencies, in the chosen coordinate order."""
    A, B, C, D = form
    gamma = a + b*I
    seeds = []
    for u, v in product(TORSION_X, repeat=2):
        if A*u*v + B*u + C*v + D == 0:
            seeds.append((E(u, 0), E(v, 0)))
    for P in points(QQbar(-B)/A):
        seeds.append((E(0), P))
    for P in points(QQbar(-C)/A):
        seeds.append((P, E(0)))

    if not gamma:
        for u in TORSION_X:
            if A*u+C:
                seeds.extend((E(u, 0), P) for P in points(QQbar(-B*u-D)/(A*u+C)))
    else:
        x = PolynomialRing(QQbar, 'x').gen()
        # v = numerator/denominator and (A*v+B) = (B*C-A*D)/denominator.
        numerator, denominator = -B*x-D, A*x+C
        determinant = B*C-A*D
        tangent = determinant**2 * (x**3-x) - gamma**2 * denominator * (
            numerator**3 - numerator*denominator**2)
        assert tangent
        for u in tangent.roots(multiplicities=False):
            if u in TORSION_X or not denominator(u):
                continue
            v = numerator(u)/denominator(u)
            for P in points(u):
                y = -determinant * P[1] / (gamma * denominator(u)**2)
                seeds.append((P, E(v, y)))

    out = []
    for P, Q in seeds:
        offset = Q - gaussian(E, P, a, b, I)
        if offset not in out:
            out.append(offset)
    return out


def graph(offset, a, b):
    algebraics = [I] if offset.is_zero() else [I, offset[0], offset[1]]
    K, values, _ = number_field_elements_from_algebraics(algebraics, minimal=True)
    F = FunctionField(K, 'u')
    u = F.gen()
    T = F['w'].gen()
    L = F.extension(T*T-u**3+u, 'w')
    curve = EllipticCurve(L, [-1, 0])
    P = curve(u, L.gen())
    R = curve(0) if offset.is_zero() else curve(*map(L, values[1:]))
    Q = R + gaussian(curve, P, a, b, L(values[0]))
    return L(u), None if Q.is_zero() else Q[0]


def even(g):
    if not g:
        return False
    a, b = g.list()
    u = a.parent().gen()
    norm = a*a-b*b*(u**3-u)
    if any(order % 2 for f in (norm.numerator(), norm.denominator())
           for _, order in f.squarefree_decomposition()):
        return False
    return all(order % 2 == 0 for _, order in g.divisor().list())


def main():
    # Row i=1 and column j=1 give u=(m+S)/D and v=(m+D)/S.
    # For -uv+u+2 = 0 the simultaneous branch pairs are
    # (infinity,1), (0,infinity), (-1,-1). Thus the Gauss bound is 5.
    total = retained = nondegenerate = 0
    for swap in (False, True):
        for a, b in product(range(-2, 3), repeat=2):
            norm = a*a+b*b
            if norm > 4 or (swap and norm == 1):
                continue
            form = (-1, 0, 1, 2) if swap else (-1, 1, 0, 2)
            for offset in offsets(form, a, b):
                total += 1
                u, v = graph(offset, a, b)
                if v is None:
                    continue  # identically zero step
                if swap:
                    u, v = v, u
                if not all(even(g) for g in (-u*v+u+2, -u*v+v+2)):
                    continue
                retained += 1
                m, s, d = u*v-1, u+1, v+1
                if any(m+i*s+j*d == 0 for i, j in product(range(-1, 2), repeat=2)):
                    continue
                cells = [m+i*s+j*d for i, j in product(range(-1, 2), repeat=2)]
                if len(set(cells)) != 9:
                    continue
                assert m*m-s*s-d*d == 0
                nondegenerate += 1
    assert nondegenerate == 2
    print(total, 'distinct graph candidates;', retained, 'even graphs;', nondegenerate,
          'nondegenerate graphs, all with image m^2-S^2-D^2=0')


if __name__ == '__main__':
    main()
