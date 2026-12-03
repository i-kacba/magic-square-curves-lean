"""Enumerate line and conic types using scalars on cells and rectangle relations.

For the supplied direction vectors each equation row has at most four entries
of modulus at most two. Every minor used for ranks has modulus at most 4^9.
Thus reduction modulo P preserves all these ranks, including the augmented
ranks testing a zero scalar or an equality of scalars.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt
import json
from pathlib import Path
from time import monotonic

P = 1_000_003
assert P > 4**9 and all(P % k for k in range(2, isqrt(P) + 1))
GRID = tuple(
    tuple(3 * (s[j] if transpose else r[i]) + (r[i] if transpose else s[j])
          for i, j in product(range(3), repeat=2))
    for r, s in product(permutations(range(3)), repeat=2)
    for transpose in (False, True)
)
ORDER = (0, 1, 2, 3, 6, 4, 5, 7, 8)
POINTS = ("0", "1", "inf")
CONIC_ROOTS = ((), ("0", "inf"), ("0", "1"), ("1", "inf"),
               ("0", "0"), ("inf", "inf"), ("1", "1"))


def reduce_row(row, basis):
    for pivot, vector in basis.items():
        factor = row[pivot]
        if factor:
            row = [(a - factor*b) % P for a, b in zip(row, vector)]
    return row


def add_row(row, basis):
    row = reduce_row(row, basis)
    if not any(row):
        return
    pivot = next(i for i, x in enumerate(row) if x)
    inverse = pow(row[pivot], -1, P)
    row = [x*inverse % P for x in row]
    for j, vector in basis.items():
        if vector[pivot]:
            basis[j] = [(a - vector[pivot]*b) % P for a, b in zip(vector, row)]
    basis[pivot] = row


def unit(i, j=None):
    row = [0]*9
    row[i] = 1
    if j is not None:
        row[j] = P-1
    return row


def spans(vectors, dimension):
    # For exact nonzero cells the coefficient vectors span precisely the
    # span of the used type vectors. The rectangle relations recover the grid.
    if dimension == 2:
        return len(vectors) >= 2
    for (a,b,c), (d,e,f), (g,h,i) in combinations(vectors, 3):
        if a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g):
            return True
    return False


def enumerate_records(vectors, roots):
    dimension = len(vectors[0])
    colors = [0]*9
    records = {}

    def visit(depth, basis, active):
        if depth == 9:
            used = set(colors) - {0}
            if not spans([vectors[i] for i in sorted(used)], dimension):
                return
            B = len({point for color in used for point in roots[color]})
            eq = any(
                colors[i] == colors[j] and not any(reduce_row(unit(i,j), basis))
                for i, j in combinations(active, 2)
            )
            family_dim = len(active) - len(basis) - 1 - (B == 2)
            records[tuple(colors)] = B, family_dim, len(active) < 9 or eq
            return
        cell = ORDER[depth]
        i, j = divmod(cell, 3)
        for color in range(len(vectors)):
            colors[cell] = color
            new_active = (*active, cell) if color else active
            new_basis = basis
            if i and j:
                new_basis = basis.copy()
                for k in range(dimension):
                    row = [0]*9
                    for index, sign in ((0,1), (cell,1), (3*i,-1), (j,-1)):
                        row[index] = sign*vectors[colors[index]][k] % P
                    add_row(row, new_basis)
                if any(index in new_basis and
                       sum(a != 0 for a in new_basis[index]) == 1 for index in new_active):
                    continue
            visit(depth+1, new_basis, new_active)

    visit(0, {}, ())
    return records


def orbit(col, permutations_of_types):
    return {tuple(t[col[i]] for i in g) for t in permutations_of_types for g in GRID}


def run_census(kind, vectors, roots, type_maps):
    t0 = monotonic()
    records = enumerate_records(vectors, roots)
    unseen = set(records)
    reps = {}
    while unseen:
        col = min(unseen)
        family = orbit(col, type_maps)
        assert all(records[c] == records[col] for c in family)
        unseen.difference_update(family)
        reps[col] = records[col]
    source = json.loads(Path(f"general/data/cube_{kind}.json").read_text())["orbits"]
    recorded = {tuple(r["col"]): (r["B"], r["family_dim"], bool(r["degenerate"])) for r in source}
    assert reps == recorded
    summary = Counter(v[0] for v in reps.values())
    nondeg = {k:v for k,v in reps.items() if not v[2]}
    print(kind, len(records), "labelled colorings", len(reps), "orbits",
          sorted(summary.items()), "nondegenerate:", nondeg,
          f"({monotonic()-t0:.2f} s)", flush=True)
    return reps


def main():
    lines = run_census(
        "lines", ((0,0), (1,0), (0,1), (1,1)), tuple((i,) for i in range(4)),
        tuple((0, *p) for p in permutations(range(1,4))),
    )
    assert len(lines) == 27 and [k for k,v in lines.items() if not v[2]] == [
        (1,2,3,2,3,1,3,1,2)
    ]
    conic_type_maps = []
    for perm in permutations(POINTS):
        change = dict(zip(POINTS, perm))
        conic_type_maps.append(tuple(
            next(i for i, r in enumerate(CONIC_ROOTS)
                 if sorted(r) == sorted(change[x] for x in roots))
            for roots in CONIC_ROOTS
        ))
    conics = run_census(
        "conics", ((0,0,0), (0,1,0), (1,-1,0), (0,1,-1),
                   (1,0,0), (0,0,1), (1,-2,1)), CONIC_ROOTS, conic_type_maps,
    )
    assert len(conics) == 63 and len([v for v in conics.values() if not v[2]]) == 2


if __name__ == "__main__":
    main()
