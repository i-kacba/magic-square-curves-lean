"""Audit Bremner's rank, saturation and fibre points (Sage Python)."""
from collections import Counter
from itertools import combinations, product
from math import gcd

from sage.all import EllipticCurve, GF, QQ, ZZ, pari, prime_range, prod
from sage.libs.eclib.all import mwrank_MordellWeil

M = 180625
S = -41496
D = 138600
GRID = tuple(product(range(-1, 2), repeat=2))
A = tuple(p for p in GRID if p not in [(-1, 0), (-1, 1)])
FORMS = {(i, j): (1, i, j) for i, j in A}
LABEL = {(-1, -1): ("XIII", 20), (0, -1): ("X", 19), (0, 0): ("XV", 18),
         (0, 1): ("IV", 20), (1, -1): ("VII", 19), (1, 0): ("XI", 19),
         (1, 1): ("VIII", 18)}
PRIMES = prime_range(5, 80)


def cross(a, b):
    return tuple(a[j] * b[k] - a[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def normalise(p):
    scale = gcd(*p) * (1 if next(x for x in p if x) > 0 else -1)
    return tuple(x // scale for x in p)


def check_halves():
    # Use the square-free twist d=154 to compute saturation on a small equation.
    d = D//30**2
    E = EllipticCurve(QQ, [-d*d, 0])
    G = [E(-98, 1176), E(350, 5880)]
    R = [E(QQ(m)/30**2, QQ(y)/30**3)
         for m, y in [(M, 205*425*565), (M+S, 23*373*527)]]
    assert [-2*g for g in G] == R
    q1 = E(QQ(-60984)/30**2, QQ(-30735936)/30**3)
    assert q1+G[1] == E(0, 0)
    assert 2*M-(M+S)-D == 289**2
    r = pari(E).ellrank()
    assert [r[0], r[1]] == [2, 2]
    assert E.torsion_order() == 4
    Emin = E.minimal_model()
    iso = E.isomorphism_to(Emin)
    mw = mwrank_MordellWeil(Emin.mwrank_curve(), True)
    for g in G:
        x, y = iso(g).xy()
        denominator = x.denominator().lcm(y.denominator())
        mw.process([[x*denominator, y*denominator, denominator]])
    ok, index, unsaturated = mw.saturate(max_prime=-1)
    assert ok and index == 1, (ok, index, unsaturated)
    print("Bremner: rank 2, torsion order 4, full saturation index", index, flush=True)


def reduction_certificate(E, point):
    # At p >= 5 the reduction map on E(Q)_tors is injective at good reduction.
    reductions = []
    for p in PRIMES:
        if ZZ(E.discriminant()) % p:
            ep = E.change_ring(GF(p))
            reductions.append((p, ep.cardinality(), ep(point)))
    bound = gcd(*(size for _, size, _ in reductions))
    for p, _, residue in reductions:
        if not (bound*residue).is_zero():
            return bound, p
    raise AssertionError("add more good primes")


def pencil_data(Q, tri, others):
    # For each direction record how many pair collisions among the other three
    # roots occur. A simple collision gives I_2, a triple collision gives I_0*.
    collisions = Counter()
    for a, b in combinations(others, 2):
        crossing = cross(FORMS[a], FORMS[b])
        collisions[normalise(cross(Q, crossing))] += 1
    through = {FORMS[c] for c in tri}
    fibres = Counter()
    for line in through:
        n = collisions.pop(line, 0)
        assert n in (0, 1)
        fibres[(0 if n == 0 else 2, True, True)] += 1
    for n in collisions.values():
        assert n in (1, 3)
        fibres[(2, False, False) if n == 1 else (0, True, False)] += 1
    correction = sum(k*(n+4 if star else n-1) for (n, star, _), k in fibres.items())
    correction_X = sum(k*(2*max(2*n-1, 0) if ram else 4*(n+4 if star else n-1))
                       for (n, star, ram), k in fibres.items())
    return correction, correction_X


def main():
    check_halves()
    intersections = {normalise(cross(FORMS[a], FORMS[b])) for a, b in combinations(A, 2)}
    triples = {q: [c for c in A if dot(FORMS[c], q) == 0] for q in intersections}
    ranks = Counter()
    zero_pencils = 0
    for Q, tri in sorted(triples.items()):
        if len(tri) != 3:
            continue
        for dropped in A:
            if dropped in tri:
                continue
            others = [c for c in A if c not in tri and c != dropped]
            B = [dot(FORMS[c], Q) for c in others]
            A0 = [dot(FORMS[c], (M, S, D)) for c in others]
            lead = prod(B)
            roots = [-QQ(lead*a)/b for a, b in zip(A0, B)]
            a2 = -sum(roots)
            a4 = sum(x*y for x, y in combinations(roots, 2))
            a6 = -prod(roots)
            E = EllipticCurve(QQ, [0, a2, 0, a4, a6])
            P = E(0, lead*prod(ZZ(a).sqrt() for a in A0))
            bound, prime = reduction_certificate(E, P)
            torsion = E.torsion_order()
            assert torsion in (4, 8) and bound % torsion == 0
            r = pari(E.minimal_model()).ellrank()
            assert r[0] == r[1]
            ranks[int(r[0])] += 1
            label, rho = LABEL[dropped]
            corr, corr_X = pencil_data(Q, tri, others)
            Y_rank, X_rank = rho-2-corr, rho-2-corr_X
            zero_pencils += Y_rank == 0
            print(Q, label, "rank", r[0], "torsion order", torsion,
                  "torsion divides", bound, "nonzero multiple mod", prime,
                  "geometric ranks", (Y_rank, X_rank), flush=True)
    assert ranks == {2: 12, 3: 4} and zero_pencils == 7


if __name__ == "__main__":
    main()
