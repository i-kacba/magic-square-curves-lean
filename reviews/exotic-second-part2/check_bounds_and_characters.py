"""Verify Miyaoka bound arithmetic and the 78 four-line characters."""
import json
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import sympy as sp


for k, canonical_square, euler in ((7, 16, 80), (8, 128, 256), (9, 576, 768)):
    c = 3 * euler - canonical_square
    bounds = []
    optimised = []
    for genus in (0, 1):
        bound = 6 * genus - 7 + 2*c
        bounds.append(bound)
        # Negative squares satisfy Y^2 <= -1 for odd e and <= -2 for even e.
        eligible = []
        for e in range(1, bound + 1):
            x = e - 3*genus + 3
            largest_square = -2 + e % 2
            if 2*x*x <= c * (largest_square + 3*e - 6*genus + 6):
                eligible.append(e)
        optimised.append(max(eligible))
    print(f"k={k}: c={c}, delta offset {4-c}, alpha=1 bounds {bounds}, "
          f"Thm 1.3(ii) bounds {optimised}, smooth bounds {(c-5, c)}")


data = Path(__file__).resolve().parents[2] / "exotic/second/data/ns_field.json"
characters = json.loads(data.read_text())["dP_characters"]
rows = [sp.Matrix([1, i, j]) for i, j in product(range(-1, 2), repeat=2)]
minors = {tri: int(sp.Matrix.hstack(*(rows[i] for i in tri)).det()) for tri in combinations(range(9), 3)}
assert max(map(abs, minors.values())) == 4
assert sum(not value for value in minors.values()) == 8
result = Counter()
for indices in combinations(range(9), 4):
    a, b, c, d = (rows[i] for i in indices)
    if not all(minors[tri] for tri in combinations(indices, 3)):
        continue
    cofactors = [(-1)**i * minors[indices[:i] + indices[i+1:]] for i in range(4)]
    assert sp.Matrix.hstack(a, b, c, d) * sp.Matrix(cofactors) == sp.zeros(3, 1)
    p, q = a.cross(b), c.cross(d)
    diagonal_constant = a.dot(q) * b.dot(q) * c.dot(p) * d.dot(p)
    assert diagonal_constant == sp.prod(cofactors)
    char = characters[",".join(map(str, indices))]
    assert diagonal_constant * char > 0
    assert sp.integer_nthroot(diagonal_constant * char, 2)[1]
    result[char] += 1
assert sum(result.values()) == len(characters) == 78
print(f"78 discriminants: {dict(sorted(result.items()))}")
