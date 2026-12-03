"""Core combinatorics of the Campedelli quotients of the seven-square surfaces.

Conventions as in surfaces/invariants/NAMES.md: cell (i, j) carries l = m + i*S + j*D.
A labelling of a seven-cell set A is a bijection A -> F_2^3 minus 0; it is determined up to
GL(3, 2) by its Fano structure, the set of seven triples of A whose labels sum to zero.
Admissible: no collinear triple of A (a triple point of the arrangement) is a Fano line.

For an admissible structure L:
  H_L  = {0} u {Fano lines}, as classes in F_2^A / diag  (the free subgroup of the covering group),
  W_L  = {0} u {complements of Fano lines} in E = even subsets of A (the characters of G / H_L).
S_A^L = X_A / H_L is the Campedelli quotient. Everything here is exact and finite.
"""
import itertools
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
IDX = {c: k for k, c in enumerate(CELLS)}


def form(c):
    """Coefficient vector (of m, S, D) of the cell form l_c."""
    return (1, c[0], c[1])


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def collinear(c1, c2, c3):
    return det3(form(c1), form(c2), form(c3)) == 0


COLLINEAR_TRIPLES = [t for t in itertools.combinations(CELLS, 3) if collinear(*t)]
assert len(COLLINEAR_TRIPLES) == 8

# the 12 lines of the affine plane AG(2, 3) on the grid {-1,0,1}^2 = F_3^2
AG3_LINES = []
for t in itertools.combinations(CELLS, 3):
    if det3(form(t[0]), form(t[1]), form(t[2])) % 3 == 0:
        AG3_LINES.append(t)
assert len(AG3_LINES) == 12
BROKEN_DIAGONALS = [t for t in AG3_LINES if t not in COLLINEAR_TRIPLES]
assert len(BROKEN_DIAGONALS) == 4


def mask(cells):
    m = 0
    for c in cells:
        m |= 1 << IDX[c]
    return m


def cells_of(msk):
    return [c for c in CELLS if msk >> IDX[c] & 1]


def popcount(x):
    return bin(x).count("1")


def load_configurations(k=7):
    with open(os.path.join(ROOT, "surfaces", "invariants", "configurations.json")) as f:
        data = json.load(f)
    out = {}
    for conf in data["configurations"]:
        if conf["k"] == k:
            out[conf["name"]] = conf
    return out


SYMMETRIES = [  # the 8 board symmetries acting on (i, j)
    lambda i, j: (i, j), lambda i, j: (-i, -j), lambda i, j: (j, i), lambda i, j: (-j, -i),
    lambda i, j: (-i, j), lambda i, j: (i, -j), lambda i, j: (j, -i), lambda i, j: (-j, i),
]


def config_name(cells, k=7):
    """Canonical name of a cell set (orbit lookup in configurations.json)."""
    confs = load_configurations(len(cells))
    target = mask(cells)
    for name, conf in confs.items():
        for orb in conf["orbit"]:
            if mask([tuple(c) for c in orb]) == target:
                return name
    raise ValueError("cell set not found")


def fano_structures(A):
    """All Fano structures on the 7-set A (as frozensets of 3-cell masks), with admissibility flag."""
    A = list(A)
    assert len(A) == 7
    seen = {}
    for perm in itertools.permutations(range(1, 8)):
        lab = dict(zip(A, perm))
        lines = frozenset(mask(t) for t in itertools.combinations(A, 3)
                          if lab[t[0]] ^ lab[t[1]] ^ lab[t[2]] == 0)
        if lines not in seen:
            seen[lines] = lab
    assert len(seen) == 30
    coll = {mask(t) for t in COLLINEAR_TRIPLES if all(c in A for c in t)}
    res = []
    for lines, lab in seen.items():
        res.append({"lines": lines, "labels": lab, "admissible": not (lines & coll)})
    return res


def admissible_structures(A):
    return [s for s in fano_structures(A) if s["admissible"]]


def W_of(A, lines):
    full = mask(A)
    return {0} | {full ^ l for l in lines}


def H_of(lines):
    return {0} | set(lines)


def even_subsets(A):
    full = mask(A)
    return [x for x in range(1 << 9) if x & ~full == 0 and popcount(x) % 2 == 0]


def span(vectors):
    """F_2-span of integer bitmasks."""
    S = {0}
    for v in vectors:
        if v not in S:
            S |= {s ^ v for s in S}
    return S


def stabiliser(A):
    full = mask(A)
    return [g for g in SYMMETRIES if mask([g(*c) for c in A]) == full]


def structure_orbits(A):
    """Admissible structures up to the stabiliser of A."""
    adm = admissible_structures(A)
    stab = stabiliser(A)
    orbits = []
    done = set()
    for s in adm:
        if s["lines"] in done:
            continue
        orb = set()
        for g in stab:
            img = frozenset(mask([g(*c) for c in cells_of(l)]) for l in s["lines"])
            orb.add(img)
        done |= orb
        orbits.append(sorted(orb, key=lambda x: sorted(x)))
    return orbits


if __name__ == "__main__":
    confs = load_configurations(7)
    for name in sorted(confs):
        A = [tuple(c) for c in confs[name]["cells"]]
        allS = fano_structures(A)
        adm = [s for s in allS if s["admissible"]]
        coll = [t for t in COLLINEAR_TRIPLES if all(c in A for c in t)]
        orbs = structure_orbits(A)
        bd = [t for t in BROKEN_DIAGONALS if all(c in A for c in t)]
        print(f"{name}: released {confs[name]['released']}, collinear triples in A: {len(coll)}, "
              f"admissible Fano structures: {len(adm)} of 30, up to Stab(A) (order {len(stabiliser(A))}): "
              f"{len(orbs)}; broken diagonals in A: {len(bd)}")
