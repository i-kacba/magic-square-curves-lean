"""Recount the even-divisor translates. Run with sage-python, 7b by default."""

import sys
from itertools import product

from sage.all import EllipticCurve, FunctionField, PolynomialRing, QQbar
from sage.rings.qqbar import number_field_elements_from_algebraics

E = EllipticCurve(QQbar, [-1, 0])
ii = QQbar(-1).sqrt()
x = PolynomialRing(QQbar, "x").gen()
branch = [0, 1, -1]
# Each chart uses D=1 in its two-row frame.
CONFIG = {
    "7b": (2, -1, -1, 3, 3),
    "7d": (2, -1, 0, 2, 7),
    "7a": (1, 1, 0, 4, 1),
    "7g": (1, 1, 2, 2, 6),
}


def gaussian(E, point, a, b, i):
    if point.is_zero():
        return point
    return a * point + b * E(-point[0], i * point[1])


def offsets(c, d, e, a, b):
    """Offsets R for the graphs (Q, [a+bi]Q+R). O-offset axial graphs are excluded."""
    gamma = a + b * ii
    if gamma == 0:
        # The zero fibre of c*x(Q)+d*x(R)-1 must be over 2-torsion.
        return [
            E(t, y)
            for u in branch
            for t in [(-e - c * QQbar(u)) / d]
            for y in set((t**3 - t).sqrt(all=True))
        ]
    seeds = [(E(0), E(0))]
    seeds += [(E(u, 0), E(v, 0)) for u, v in product(branch, repeat=2)
              if c*u + d*v + e == 0]
    v = (-e - c*x) / d
    tangent = c**2 * (x**3 - x) - (d*gamma)**2 * (v**3 - v)
    # For 7a in the split case the parallel components contribute no isolated
    # smooth contact. The other component meets any distinct parallel translate
    # transversely, so every even candidate already comes from a node.
    for u in tangent.roots(multiplicities=False) if tangent else []:
        if u in branch:
            continue
        for y in (u**3 - u).sqrt(all=True):
            seeds.append((E(u, y), E(v(u), -c*y/(d*gamma))))
    result = []
    for A, B in seeds:
        shift = B - gaussian(E, A, a, b, ii)
        if shift not in result:
            result.append(shift)
    return result


def functions(shift, a, b):
    values = [ii] + ([] if shift.is_zero() else list(shift)[:2])
    K, vals, _ = number_field_elements_from_algebraics(values, minimal=True)
    F = FunctionField(K, "u")
    u = F.gen()
    V = F["v"].gen()
    L = F.extension(V**2 - u**3 + u, "v")
    EL = EllipticCurve(L, [-1, 0])
    Q = EL(u, L.gen())
    R = EL(0) if shift.is_zero() else EL(*map(L, vals[1:]))
    return L(u), (gaussian(EL, Q, a, b, L(vals[0])) + R)[0]


def main():
    name = sys.argv[1] if len(sys.argv) > 1 else "7b"
    c, d, e, nodes, expected = CONFIG[name]
    images = set()
    total = even = directions = 0
    for swap in (False, True):
        for a, b in product(range(-2, 3), repeat=2):
            norm = a*a + b*b
            if norm not in (0, 1, 2, 4, 5) or norm > 7-nodes or (swap and norm == 1):
                continue
            directions += 1
            shifts = offsets(d, c, e, a, b) if swap else offsets(c, d, e, a, b)
            for shift in shifts:
                total += 1
                u, v = functions(shift, a, b)
                if swap:
                    u, v = v, u
                g = c*u + d*v + e
                if g == 0:
                    assert name == "7a"
                    continue
                # The norm pushes forward the divisor. An odd norm valuation
                # certifies an odd place upstairs. Use the exact divisor if
                # parity could have been lost in the pushforward.
                a0, a1 = g.list()
                parameter = a0.parent().gen()
                norm_g = a0*a0 - a1*a1*(parameter**3-parameter)
                odd_norm = any(e0 % 2 for f in (norm_g.numerator(), norm_g.denominator())
                               for _, e0 in f.squarefree_decomposition())
                if odd_norm:
                    print(swap, a, b, shift, "odd norm", flush=True)
                    continue
                odd = sum(p.degree() for p, order in g.divisor().list() if order % 2)
                print(swap, a, b, shift, "odd places", odd, flush=True)
                if odd:
                    continue
                even += 1
                # D=1 chart, m=u, S=v-u. Test all possible zero cells and coincidences.
                m, s = (u, v-u) if name in ("7b", "7d") else ((u+v)/2, (v-u)/2)
                cells = [m+i*s+j for i, j in product(range(-1, 2), repeat=2)]
                if 0 in cells or len(set(cells)) != 9:
                    continue
                if name == "7b":
                    known = {"2m-D": 2*u-1, "m+S+3D": v+3,
                             "m^2+mS+SD+D^2": u*v+v-u+1}
                elif name == "7d":
                    known = {"2m-D": 2*u-1, "2m+D": 2*u+1, "m+S-2D": v-2, "m+S+2D": v+2,
                             "2m+S": u+v, "quartic": 4*u*(u*u-1)*v+(u*u+1)**2,
                             "quintic": u*(v*v+1)**2-4*v*(v*v-1)}
                elif name == "7a":
                    known = {"m^2+S^2-D^2 (canonical)": u*v+1}
                else:
                    known = {"m+2S-D (canonical)": u+2, "m+2S+D (canonical)": v+2,
                             "m+3S-D (canonical)": u+3, "m+3S+D (canonical)": v+3,
                             "m^2-S^2-D^2": u*v-1,
                             "Phi": (m*m-s*s)**2-8*m**3+8*m*s*s+2*m*m
                                    +14*s*s+8*m+1}
                hit = [eq for eq, f in known.items() if f == 0]
                assert len(hit) == 1, (swap, a, b, shift)
                images.update(hit)
    assert len(images) == expected
    print(name, directions, "directions,", total, "distinct affine translates,",
          even, "even translates. Non-degenerate images:", sorted(images))


if __name__ == "__main__":
    main()
