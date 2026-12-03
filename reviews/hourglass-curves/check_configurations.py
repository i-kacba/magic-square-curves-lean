"""Check the three-node condition and match the six conics to the census."""
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path


def read_json(path):
    return json.loads(Path(path).read_text())


def orbit(cells):
    return {
        frozenset((s*i, t*j) if not swap else (s*j, t*i) for i, j in cells)
        for s, t in product((-1, 1), repeat=2) for swap in (False, True)
    }


configs = read_json("surfaces/invariants/configurations.json")["configurations"]
grid = set(product((-1, 0, 1), repeat=2))
representatives = {}
for config in configs:
    cells = tuple(map(tuple, config["cells"]))
    for c in orbit(cells):
        assert c not in representatives or representatives[c] == config["name"]
        representatives[c] = config["name"]

three_nodes = set()
for released in combinations(grid, 2):
    kept = grid - set(released)
    for c in kept:
        # Distinct projective directions of collinear pairs through c.
        pairs = []
        for (i, j), (k, l) in combinations(kept - {c}, 2):
            if (i-c[0])*(l-c[1]) == (j-c[1])*(k-c[0]):
                pairs.append(((i, j), (k, l)))
        if len(pairs) == 3:
            assert len({point for pair in pairs for point in pair}) == 6
            three_nodes.add((representatives[frozenset(kept)], c == (0, 0),
                             representatives[frozenset(kept - {c})]))
assert three_nodes == {("7a", True, "6k"), ("7c", False, "6o"), ("7f", True, "6p")}
print(sorted(three_nodes))

# Symmetric matrices are normalized by the coefficient of m^2. Entries are
# pairs (rational part, coefficient of sqrt(3)).
kept = grid - {(-1, 1), (1, -1)}
rows = read_json("search/low-degree/quadratic_conics_relative.json")["raw_records"]
found = set()
for row in rows:
    if row["d"] != 3 or set(map(tuple, row["cells"])) != kept:
        continue
    M = tuple(tuple(map(Fraction, entry)) for entry in row["matrix_exact"])
    entries = tuple(M[i] for i in (0, 1, 2, 4, 5, 8))
    found.add(entries)
    found.add(tuple((r, -s) for r, s in entries))
A, B = Fraction(1, 4), Fraction(1, 2)
for s in (-1, 1):
    assert ((1, 0), (0, s*A), (0, -s*A), (0, 0), (-B, 0), (0, 0)) in found
    assert ((1, 0), (0, s*B), (0, s*A), (1, 0), (B, 0), (0, 0)) in found
    assert ((1, 0), (0, s*A), (0, s*B), (0, 0), (B, 0), (1, 0)) in found
print("All six conics are in the quadratic conic census after conjugation")
