"""Seven-line K3 and Enriques quotients of a seven-square surface X_A with
deg(X_A -> Y) <= 8 (r = dim W >= 3), in the coordinates of A itself
(PART2.md, section 3).  Default: Bremner's configuration 7b in Bremner's
coordinates (released cells (-1,0), (-1,1)).

For every such W (up to Stab(A)) print: r, singularities, the Q4 points P1, P2
(, P3), the cell line M through them, the other lines through each Q4 point,
the remaining lines, and the crossing points over which X_A -> Y_W can ramify
(those p with dim W_p < number of lines of A through p).

Run:  python sevenline_k3.py [7b|A-mask]
"""
import sys
from collections import Counter

from arrangement import (CELLS, D4, IDX, POINTS, act, bits, cellname, cross, form, normalize,
                         popcount, setname)
from catalogue import dim, invariants, local_type, subspaces


def bremner_A():
    return sum(1 << IDX[c] for c in CELLS if c not in [(-1, 0), (-1, 1)])


def special_points(W, A):
    out = []
    for p, Lp in POINTS.items():
        lines = Lp & A
        if popcount(lines) < 2:
            continue
        Wp = frozenset(T & Lp for T in W)
        if dim(Wp) < popcount(lines):
            out.append((p, setname(lines), local_type(W, Lp)[0]))
    return out


def basis(W):
    b, span = [], {0}
    for T in sorted(W, key=lambda T: (popcount(T), T)):
        if T not in span:
            b.append(T)
            span |= {s ^ T for s in span}
    return b


def main(A):
    Abits = bits(A)
    E_A = [(1 << Abits[0]) | (1 << c) for c in Abits[1:]]
    stab = [g for g in D4 if act(g, A) == A]
    seen = set()
    rows = []
    for W in subspaces(E_A):
        if dim(W) < 3:
            continue
        key = min(tuple(sorted(act(g, T) for T in W)) for g in stab)
        if key in seen:
            continue
        seen.add(key)
        inv = invariants(W)
        if inv['n'] != 7 or not (inv['kind'].startswith('K3') or inv['kind'].startswith('Enriques')):
            continue
        q = [tuple(p) for p in inv['q4']]
        M = normalize(cross(q[0], q[1]))
        Mcell = [c for c in range(9) if normalize(form(c)) == M][0]
        thru = {p: [c for c in Abits if sum(a * b for a, b in zip(form(c), p)) == 0] for p in q}
        rest = [c for c in Abits if all(c not in thru[p] for p in q)]
        rows.append((inv['r'], inv, q, Mcell, thru, rest, W))
    rows.sort(key=lambda r: -r[0])
    for r, inv, q, Mcell, thru, rest, W in rows:
        print(f"r={r} (deg X_A->Y = {2 ** (6 - r)}) {inv['kind']}, chi={inv['chi']}, sing {inv['sings']}")
        print(f"   Q4 points {q}; M = {cellname(Mcell)}")
        for p in q:
            print(f"   lines through {p}: {[cellname(c) for c in thru[p]]}")
        print(f"   remaining lines: {[cellname(c) for c in rest]}")
        print(f"   W basis: {'; '.join(setname(T) for T in basis(W))}")
        print(f"   crossing points where X_A -> Y_W can ramify: {special_points(W, A)}")
    print(f"# {len(rows)} classes with r >= 3")


if __name__ == '__main__':
    main(bremner_A())
