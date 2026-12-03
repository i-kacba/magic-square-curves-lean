"""Independent branch-pattern enumeration from the cell incidence geometry."""
import json
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CENSUS = ROOT / "search/branch-census/census.json"
CELLS = tuple(product((-1, 0, 1), repeat=2))
SYMMETRIES = tuple(product((0, 1), (1, -1), (1, -1)))


def act(cell, transformation):
    swap, a, b = transformation
    i, j = cell[::(-1 if swap else 1)]
    return a*i, b*j


def normal(P):
    g = gcd(*P)
    if next(x for x in P if x) < 0:
        g = -g
    return tuple(x//g for x in P)


def crossing(a, b):
    i, j = a
    k, l = b
    return normal((i*l-j*k, j-l, k-i))


def on(P, cell):
    return P[0] + P[1]*cell[0] + P[2]*cell[1] == 0


def pattern_sets(A, degree):
    A = frozenset(A)
    masks = []
    for k in (1, 2, 3):
        for mask in combinations(sorted(A), k):
            point = crossing(*mask[:2]) if k > 1 else None
            if k == 3 and not on(point, mask[2]):
                continue
            odd = sum(1 << CELLS.index(c) for c in mask)
            budget = tuple(1 if c in mask else 2 if point and on(point, c) else 0
                           for c in sorted(A))
            masks.append((odd, point, budget))
    dictionaries = []
    for transformation in SYMMETRIES:
        if {act(c, transformation) for c in A} != A:
            continue
        replace = {1 << n: 1 << CELLS.index(act(c, transformation)) for n, c in enumerate(CELLS)}
        dictionaries.append({o: sum(v for bit, v in replace.items() if o & bit) for o, _, _ in masks})
    target = sum(1 << CELLS.index(c) for c in A) if degree % 2 else 0
    counts = Counter()
    reps = set()
    for b in range(5):
        for selection in combinations_with_replacement(masks, b):
            odd, pinned, budgets = zip(*selection) if selection else ((), (), ())
            xor = 0
            for o in odd:
                xor ^= o
            if xor != target:
                continue
            counts["parity"] += 1
            if any(sum(vals) > degree for vals in zip(*budgets)):
                continue
            groups = Counter(p for p in pinned if p is not None)
            if sum(n*(n-1) for n in groups.values()) > (degree-1)*(degree-2):
                continue
            counts["admissible"] += 1
            key = min(tuple(sorted(g[o] for o in odd)) for g in dictionaries)
            reps.add(key)
    return counts, reps


def mask_key(masks):
    return tuple(sorted(sum(1 << CELLS.index(tuple(c)) for c in mask) for mask in masks))


def main():
    runs = json.loads(CENSUS.read_text())["runs"]
    for run in runs:
        degree = run["degree"]
        if degree != 3 or run["kind"] != "rational":
            continue
        stats, reps = pattern_sets(map(tuple, run["cells"]), degree)
        p = run["patterns"]
        assert (stats["parity"], stats["admissible"], len(reps)) == (
            p["parity_before_symmetry"], p["admissible_before_symmetry"], p["orbits"])
        print(run["config"], degree, len(reps), dict(sorted(Counter(map(len, reps)).items())))
    totals = Counter()
    for run in runs:
        if run["degree"] != 3 or run["kind"] != "rational":
            continue
        k = len(run["cells"])
        for degree in (4, 5):
            stats, reps = pattern_sets(map(tuple, run["cells"]), degree)
            totals[k, degree] += len(reps)
            print(run["config"], degree, len(reps), dict(sorted(Counter(map(len, reps)).items())))
    assert dict(totals) == {(7, 4): 3898, (7, 5): 1095, (8, 4): 1711,
                            (8, 5): 287, (9, 4): 374, (9, 5): 31}
    print("Degree 4/5 totals:", dict(sorted(totals.items())))


if __name__ == "__main__":
    main()
